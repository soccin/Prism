#!/bin/bash
# Test the samplesheet warning of runOncoanalyser.sh with a stub nextflow:
# which samplesheet is saved, when the warning is printed, and that the run
# proceeds. Run it after a change to runOncoanalyser.sh (about 12 seconds):
#
#   ./Prism/docs/scripts/testSamplesheetWarning.sh PRISM_DIR TEST_ROOT
#
# TEST_ROOT must not exist; use a folder outside the repo and any project
# folder, for example /localscratch/soccin/samplesheet_test. PRISM_DIR is
# only read: the script and conf/ are copied to TEST_ROOT. Submits nothing
# and starts no real Nextflow. The head temp folders of the test runs
# (/localscratch/soccin/oncoanalyser) are removed; TEST_ROOT is kept, with
# the messages as printed in message_*.txt. Prints one line per check and
# exits 1 if one fails. The cases are listed in docs/NF_SCRIPTING_INFO.md
# section 7.
set -u

if [ $# -ne 2 ]; then
    echo "Usage: testSamplesheetWarning.sh PRISM_DIR TEST_ROOT" >&2
    exit 2
fi
SRC=$(realpath "$1")
mkdir "$2" || exit 2
ROOT=$(realpath "$2")
SAVED=oncoanalyser_input.run.csv
NFAIL=0
NCHECK=0

PRISM=$ROOT/Prism
mkdir -p "$PRISM/bin" "$PRISM/conf"
cp "$SRC/runOncoanalyser.sh" "$PRISM/"
cp "$SRC/conf/ENV.sh" "$SRC/conf/iris.config" "$SRC/conf/params.yaml" \
    "$SRC/conf/genome_GRCh38_hmf.config" "$PRISM/conf/"
cat > "$PRISM/bin/nextflow" <<'STUB'
#!/bin/bash
# Stub: prints its arguments, starts nothing.
echo "STUB_NEXTFLOW $*"
exit "${STUB_EXIT:-0}"
STUB
chmod +x "$PRISM/bin/nextflow" "$PRISM/runOncoanalyser.sh"
RUN=$PRISM/runOncoanalyser.sh

# First in PATH:
# - mktemp that logs each folder it makes;
# - ln that, if RACE_SHEET is set, first saves that sheet as the target:
#   another run that saves its samplesheet just before this one.
mkdir "$ROOT/shim"
cat > "$ROOT/shim/mktemp" <<'SHIM'
#!/bin/bash
d=$(/usr/bin/mktemp "$@") || exit
echo "$d" >> "$MKTEMP_LOG"
echo "$d"
SHIM
cat > "$ROOT/shim/ln" <<'SHIM'
#!/bin/bash
if [ -n "${RACE_SHEET:-}" ]; then
    cp "$RACE_SHEET" "$2"
    chmod a-w "$2"
fi
exec /usr/bin/ln "$@"
SHIM
chmod +x "$ROOT/shim/mktemp" "$ROOT/shim/ln"
export PATH=$ROOT/shim:$PATH
export MKTEMP_LOG=$ROOT/mktemp.txt
: > "$MKTEMP_LOG"

check() {  # check DESCRIPTION COMMAND...
    local what=$1
    shift
    NCHECK=$((NCHECK + 1))
    if "$@"; then
        echo "  ok    $what"
    else
        echo "  FAIL  $what"
        NFAIL=$((NFAIL + 1))
    fi
}
no() { ! "$@"; }
project() {  # new project folder with sheets A, B and C
    P=$ROOT/$1
    mkdir "$P"
    printf 'group_id,sample_id\nG1,S1\n' > "$P/A.csv"
    printf 'group_id,sample_id\nG1,S1\nG2,S2\n' > "$P/B.csv"
    printf 'group_id,sample_id\nG1,S1' > "$P/C.csv"
    echo "== $1"
}
BASE=(-u SLURM_JOB_ID -u SBATCH_SCRIPT_DIR)
ENVV=("${BASE[@]}")
run() {  # run NAME ARGS...: sets STATUS, OUT (stdout) and ERR (stderr)
    OUT=$P/$1.out
    ERR=$P/$1.err
    shift
    STATUS=0
    env -C "$P" "${ENVV[@]}" "$RUN" "$@" > "$OUT" 2> "$ERR" || STATUS=$?
}
started_with() { grep -q -- "^STUB_NEXTFLOW run .*--input $1 -resume\$" "$OUT"; }
warned() { [ "$(head -1 "$ERR" | cut -d: -f1)" = WARNING ]; }
quiet() { [ ! -s "$ERR" ]; }
says() { grep -qF -- "$2" "$1"; }
state() { stat -c '%i %a %s %Y' "$P/$SAVED"; md5sum < "$P/$SAVED"; }
no_tmp() { [ -z "$(find "$P" -name "$SAVED.tmp*")" ]; }

project first_and_later
run 1 A.csv
check "first run: exit 0" test "$STATUS" -eq 0
check "first run: nextflow started" started_with "$P/A.csv"
check "first run: copy equals the sheet" cmp -s "$P/A.csv" "$P/$SAVED"
check "first run: copy is read-only" test -z "$(find "$P/$SAVED" -perm /222)"
check "first run: says it saved" says "$OUT" "Saved the samplesheet as $P/$SAVED"
check "first run: nothing on stderr" quiet
check "first run: no NOTE" no says "$OUT" "NOTE:"
check "first run: no temp copy left" no_tmp
check "first four log lines" test \
    "$(head -4 "$OUT" | cut -d= -f1 | tr '\n' ' ')" = "PRISM INPUT NXF_WORK TMPDIR "
mkdir -p "$P/out/G1" "$P/out/pipeline_info"
S0=$(state)
run 2 A.csv "$P"
check "same sheet with WORK_DIR: started" started_with "$P/A.csv"
check "same sheet: WORK_DIR used" says "$OUT" "NXF_WORK=$P"
check "same sheet: no warning" quiet
check "same sheet: nothing saved again" no says "$OUT" "Saved the samplesheet"
mkdir "$P/sub"
cp "$P/A.csv" "$P/sub/other.csv"
run 3 sub/other.csv
check "same content, other path: started" started_with "$P/sub/other.csv"
check "same content, other path: no warning" quiet
run 4 "$SAVED"
check "saved copy as input: started" started_with "$P/$SAVED"
check "saved copy as input: no warning" quiet
run 5 B.csv
check "other sheet: exit 0" test "$STATUS" -eq 0
check "other sheet: started with the given sheet" started_with "$P/B.csv"
check "other sheet: stderr starts with WARNING:" warned
check "other sheet: given file named" says "$ERR" "given: $P/B.csv"
check "other sheet: saved file named" says "$ERR" "saved: $P/$SAVED"
check "other sheet: diff command" says "$ERR" "diff \"$P/$SAVED\" \"$P/B.csv\""
check "other sheet: consequence" says "$ERR" "go to the same out/"
check "other sheet: post-processing named" says "$ERR" "postOA.sh"
check "other sheet: new folder advice" says "$ERR" "new project"
check "other sheet: no rm advice" no says "$ERR" "rm -f"
check "other sheet: does not claim a save" no says "$OUT" "Saved the samplesheet"
eval "$(grep '^ *diff "' "$ERR")" > "$P/5.diff"
check "other sheet: printed diff command works" says "$P/5.diff" "> G2,S2"
cp "$ERR" "$ROOT/message_changed.txt"
ENVV+=(STUB_EXIT=7)
run 6 B.csv
ENVV=("${BASE[@]}")
check "again, nextflow fails: its exit status" test "$STATUS" -eq 7
check "again, nextflow fails: warning printed" warned
run 7 C.csv
check "last newline missing: warning" warned
check "last newline missing: started" started_with "$P/C.csv"
ENVV=(-u SBATCH_SCRIPT_DIR SLURM_JOB_ID=1)
run 8 B.csv
ENVV=("${BASE[@]}")
check "SLURM_JOB_ID set: warning" warned
check "SLURM_JOB_ID set: started" started_with "$P/B.csv"
check "copy unchanged (inode, mode, size, mtime, content)" test "$S0" = "$(state)"
run 9 A.csv
check "first sheet again: no warning" quiet
# One log for stdout and stderr, as in a SLURM job
env -C "$P" "${ENVV[@]}" "$RUN" B.csv > "$P/job.log" 2>&1
check "job log: TMPDIR=, WARNING:, nextflow in this order" test \
    "$(grep -oE '^(TMPDIR=|WARNING:|STUB_NEXTFLOW)' "$P/job.log" | tr '\n' ' ')" \
    = "TMPDIR= WARNING: STUB_NEXTFLOW "
cp "$P/job.log" "$ROOT/message_job_log.txt"

project copy_unreadable
run 1 A.csv
chmod 000 "$P/$SAVED"
S0=$(stat -c '%i %a %s %Y' "$P/$SAVED")
run 2 A.csv
check "started" started_with "$P/A.csv"
check "exit 0" test "$STATUS" -eq 0
check "warning" warned
check "says it cannot compare" says "$ERR" "cannot compare"
check "copy unchanged" test "$S0" = "$(stat -c '%i %a %s %Y' "$P/$SAVED")"
cp "$ERR" "$ROOT/message_cannot_compare.txt"

project copy_not_a_file
mkdir "$P/$SAVED"
run 1 A.csv
check "started" started_with "$P/A.csv"
# cmp prints its own reason ("Is a directory") before the warning
check "warning" says "$ERR" "WARNING: cannot compare"
check "folder left empty" test -z "$(ls -A "$P/$SAVED")"

project copy_broken_link
ln -s "$P/missing.csv" "$P/$SAVED"
run 1 A.csv
check "started" started_with "$P/A.csv"
check "warning" warned
check "does not claim a save" no says "$OUT" "Saved the samplesheet"
check "says it did not save" says "$OUT" "Did not save this samplesheet"
check "link kept" test -L "$P/$SAVED"
check "no temp copy left" no_tmp

# out/ as a real folder and as a symbolic link: same behavior
for kind in folder link; do
    project "out_${kind}_without_copy"
    if [ "$kind" = link ]; then
        mkdir -p "$ROOT/elsewhere/G1"
        ln -s "$ROOT/elsewhere" "$P/out"
    else
        mkdir -p "$P/out/G1"
    fi
    run 1 A.csv
    check "started" started_with "$P/A.csv"
    check "NOTE printed" says "$OUT" "NOTE: $P/out exists"
    check "copy saved" cmp -s "$P/A.csv" "$P/$SAVED"
    check "says it saved" says "$OUT" "Saved the samplesheet as $P/$SAVED"
    check "no warning" quiet
    cp "$OUT" "$ROOT/message_no_copy_$kind.txt"
    S0=$(state)
    run 2 A.csv
    check "same sheet: no warning" quiet
    check "same sheet: no NOTE" no says "$OUT" "NOTE:"
    run 3 B.csv
    check "other sheet: warning" warned
    check "other sheet: started" started_with "$P/B.csv"
    check "copy unchanged" test "$S0" = "$(state)"
    sed "s|$P|PROJECT|g" "$ERR" > "$ROOT/warning_out_$kind.txt"
done
check "same warning for folder and link" cmp -s \
    "$ROOT/warning_out_folder.txt" "$ROOT/warning_out_link.txt"

project stopped_by_other_check
run 1 A.csv "$P/no_such_work_dir"
check "missing WORK_DIR: exit 1" test "$STATUS" -eq 1
check "missing WORK_DIR: no copy saved" no test -e "$P/$SAVED"
run 2 no_such.csv
check "missing sheet: exit 1" test "$STATUS" -eq 1
check "missing sheet: no copy saved" no test -e "$P/$SAVED"

# Another run saves its sheet just before this one's ln (every time)
for sheet in A B; do
    for out in no_out with_out; do
        project "race_lost_to_${sheet}_$out"
        [ "$out" = with_out ] && mkdir "$P/out"
        ENVV+=("RACE_SHEET=$P/$sheet.csv")
        run 1 A.csv
        ENVV=("${BASE[@]}")
        check "started" started_with "$P/A.csv"
        check "does not claim a save" no grep -qi "saved the" "$OUT"
        check "says it did not save" says "$OUT" "Did not save this samplesheet"
        check "gives the reason" says "$OUT" "File exists"
        check "copy is the other run's" cmp -s "$P/$sheet.csv" "$P/$SAVED"
        check "no temp copy left" no_tmp
        if [ "$sheet" = A ]; then
            check "same content: no warning" quiet
        else
            check "other content: warning" warned
        fi
        if [ "$out" = with_out ]; then
            check "NOTE printed" says "$OUT" "NOTE: $P/out exists"
        else
            check "no NOTE" no says "$OUT" "NOTE:"
        fi
    done
done
cp "$OUT" "$ROOT/message_race_lost.txt"

project started_together
BAD_START=0
BAD_SAVE=0
BAD_WARN=0
LOST_LN=0
for i in $(seq 1 20); do
    mkdir "$P/$i"
    for s in A B; do
        env -C "$P/$i" "${ENVV[@]}" "$RUN" "$P/$s.csv" \
            > "$P/$i/$s.out" 2> "$P/$i/$s.err" &
    done
    [ $((i % 5)) -eq 0 ] && wait    # five pairs at a time
done
wait
for i in $(seq 1 20); do
    n=$(cat "$P/$i/A.out" "$P/$i/B.out" | grep -c '^STUB_NEXTFLOW run')
    [ "$n" -eq 2 ] || BAD_START=$((BAD_START + 1))
    if cmp -s "$P/A.csv" "$P/$i/$SAVED"; then won=A; lost=B; else won=B; lost=A; fi
    cmp -s "$P/$won.csv" "$P/$i/$SAVED" || BAD_SAVE=$((BAD_SAVE + 1))
    grep -q '^Saved the' "$P/$i/$won.out" || BAD_SAVE=$((BAD_SAVE + 1))
    grep -q '^Saved the' "$P/$i/$lost.out" && BAD_SAVE=$((BAD_SAVE + 1))
    [ -s "$P/$i/$won.err" ] && BAD_WARN=$((BAD_WARN + 1))
    grep -q '^WARNING:' "$P/$i/$lost.err" || BAD_WARN=$((BAD_WARN + 1))
    grep -q '^Did not save' "$P/$i/$lost.out" && LOST_LN=$((LOST_LN + 1))
done
check "20 pairs: both started" test "$BAD_START" -eq 0
check "20 pairs: only the run that saved says so" test "$BAD_SAVE" -eq 0
check "20 pairs: only the other run warns" test "$BAD_WARN" -eq 0
check "20 pairs: no temp copy left" no_tmp
echo "  (ln failed in $LOST_LN of 20 pairs)"

# Remove the empty head temp folders these runs made: rmdir on the exact
# paths the mktemp above logged; a folder with content is kept.
NTEMP=0
while read -r d; do
    rmdir "$d" && NTEMP=$((NTEMP + 1))
done < "$MKTEMP_LOG"
echo "removed $NTEMP of $(wc -l < "$MKTEMP_LOG") head temp folders"

echo "$NCHECK checks, $NFAIL failed"
[ "$NFAIL" -eq 0 ]
