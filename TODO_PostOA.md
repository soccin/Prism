# TODO: postOA.sh

Code changes to `postOA.sh` and its scripts, found in the documentation
audit for v1.0.0 (2026-11-29) and left out of that release because they
change code or need a rebuild. The docs of v1.0.0 describe the code as
it is. Remove an item when it is done.

## 1. Wrong descriptions of four columns in the SV table dictionary

Four columns that Prism adds are described as LINX columns that do not
exist (`docs/sv_cohort_filtered.columns.csv` rows 383, 384, 403, 421):

| Column | Says | Is |
|---|---|---|
| `linx_fusion_n` | "LINX fusion.tsv column n ..., a list" | integer: number of LINX `fusion.tsv` rows this SV takes part in |
| `linx_fusion_side` | "LINX fusion.tsv column side" | list: the side of each of those fusions this SV is on, 5p or 3p (added by Prism) |
| `linx_link_n` | "LINX links.tsv column n ..., a list" | integer: number of LINX `links.tsv` rows of this SV |
| `linx_cluster_driver_n` | "LINX drivers.tsv column n ..., a list" | integer: number of LINX `drivers.tsv` rows of the event's cluster |

Cause: in `describe()` of `scripts/svCohort.R` (about line 1336) only
`linx_bnd_n` has its own branch; these four fall through to the
generic `linx_fusion_`, `linx_link_` and `linx_cluster_driver_`
branches.

Status (2026-12-05): step 1 done on branch `fix/postoa-01`; rebuild
pending.

Fix:

1. Add a branch for each of the four, before the generic branches.
2. Rebuild (`sbatch ./Prism/postOA.sh`). The run stops at the
   dictionary check and writes `sv_cohort_filtered.columns.new.csv`;
   check that only these four rows differ, copy it over
   `docs/sv_cohort_filtered.columns.csv`, and rebuild.
3. Rerun `svReport.R` and the reports after it (`CLAUDE.md`).

## 2. Region tracks are read with readr's default NA and quote handling

`docs/prism_methods.md` says every input is read as text with no quote
handling and no value turned into NA. The BED region tracks
(`read_bed()`, about line 533 of `scripts/svCohort.R`) and the
RepeatMasker file (about line 565) are read with readr's defaults, so a
label written `NA` or in double quotes would not be kept as written.
The v1.0.0 docs record this as an exception.

Fix: pass `quote = "", na = character()` in both `read_tsv()` calls,
remove the exception from `prism_methods.md` ("Every file is read as
text"), rebuild, and, because the region columns are computed columns,
run `docs/scripts/spotCheckSvCohort.R` as a job and record the result
in `prism_methods.md` section 1.5. Expected: no value changes (no
track label in use is `NA` or quoted); confirm that.

Status (2026-12-05): code done on branch `fix/postoa-01`. Both files
are now read with `read_chr()`, the reader of every other input
(`quote = ""`, `na = character()`, also `trim_ws = FALSE`); the
exception is removed from `prism_methods.md`. Pending: confirm on the
track files that the old and new readers give the same values, rebuild,
spot check.

## After any of these

- Run the checks in `CLAUDE.md` ("Checks after a change").
- Items 1 and 2: `postOA.sh` step 4 (`checkSvCohort.R`) runs in the
  rebuild; it must pass.
- Add the change to `CHANGELOG.md` under the next version.
