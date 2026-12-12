# Issues

Open work on Prism. Add new items at the end.

## 1. Revisit the per-gene count over the cohort

**Status:** open again since 2026-12-05. The unified SV + CNV report
(`scripts/svCnvReport.R`, 2026-11-25), which had addressed most of it,
was removed on 2026-12-05 (user decision); combining SV, copy number
and small variants per gene is left to the cohort reports that will
replace the current ones. Open: everything under "What is still open"
below, and a combined per-gene count. Since 2026-12-12 the cohort
report (`prism_report.xlsx`) has no event tables at all (user decision
of 2026-12-11), so the per-gene counts belong to the SV, CNV and SNV
reports, or to a report that combines them. The sections from
"Background" on are history.

### Where the per-gene counts are now

Three per-gene counts exist, one per event class, each a number of
distinct tumors:

- SV: sheet `genes` of `res/prism/sv/prism_sv_report.xlsx`
  (protein-coding genes with 2 or more tumors in a count;
  `docs/SV_REPORT.md`).
- Copy number: sheet `genes` of `res/prism/cnv/prism_cnv_report.xlsx`
  (protein-coding genes with AMP or DEL by PURPLE's rules applied to
  all genes, records PURPLE's QC rule drops left out; tumors with AMP,
  with DEL, in total, and how many have a matched normal;
  `docs/CNV_REPORT.md` section 5).
- Small variants: sheet `genes` of
  `res/prism/snv/prism_snv_report.xlsx` (PASS protein-changing
  variants in protein-coding genes; `driver_count` = tumors with a
  variant PURPLE flags REPORTED; per-class counts; `with_normal`;
  `docs/SNV_REPORT.md`; user decisions of 2026-12-07).

The table below is the state of the removed unified report's sheet
`genes` (2026-11-29), kept as the record of what was decided:

| Point to decide | State in sheet `genes` |
|---|---|
| The question and for whom | Decided: which genes are altered by an SV or a copy number record, in how many tumors |
| Which events count; one ranking per type | Decided: disruption, fusion of two different genes, AMP, PARTIAL_AMP, DEL, LOH. One combined count (`tumors_all_altered`, `tumors_hc_altered`) and one column per kind. Small variants are not counted (`SV_CNV_ISSUES.md` 2.10) |
| Samples without a matched normal | Partly: `has_normal` column; counts are not split by it (`SV_CNV_ISSUES.md` 1.7) |
| Copy number per gene or per region | Deferred to the Prism CNV report (`SV_CNV_ISSUES.md` 1.1, 1.4, 1.5). ORANGE reports panel genes only, so neighboring genes do not fill the top rows for now. 2026-12-05: the Prism CNV report counts per gene for all genes; per region is still open, so one large event puts every gene it covers in its sheet `genes` |
| One table, not three | Done |

Of the problems listed below, that sheet removed the duplicate counts,
the three tables, the missing LOH and the neighboring genes of a large
copy number event. Still present when it was removed, each tracked in
`docs/SV_CNV_ISSUES.md`:

- tumors without a matched normal are counted with the others (1.7);
- `tumors_hc_altered` counts every copy number record, even when the
  events at its ends are not high confidence (1.9, 2.2); this is the
  shared-breakend problem below in another form;
- no tumor-count cutoff, 12,026 genes (report of 2026-12-05); a gene
  filter is not chosen
  (2.3);
- large genes lead the list (2.5).

### What is still open

- **Small variants.** Since 2026-12-07 the Prism SNV report has its
  own per-gene count (see above), which settles which variants count
  (PASS protein-changing, REPORTED as column `driver`) and keeps
  tumor-only tumors with a `with_normal` count. Still open is their
  use in a combined count. The text below is from before that report.
  The old tables counted mutations, truncating
  variants, hotspots and biallelic calls; sheet `genes` does not. The
  data were in the cohort report's `data/somatic_variants.csv`
  (removed 2026-12-12; the SNV report holds these variants now) (PASS
  coding variants, report of 2026-12-05 on the second run: 2,688 in
  2,299 genes, 103 REPORTED). 2,210 of the 2,688 are in the 6 tumors
  without a matched normal (934 in one cell line), so the rule for those tumors decides
  what a mutation count means. To decide before adding them to a
  per-gene count:
  - which variants count: all PASS coding, REPORTED only, or
    truncating and hotspot;
  - whether a mutation makes a gene altered (counts toward a combined
    count) or gets its own count column only;
  - how tumors without a matched normal are counted: with the others,
    in split columns, or left out.
- **Pipeline driver count** (`n_pipeline_driver` in the old tables,
  from the cohort report's `drivers.csv`, removed 2026-12-12): only for
  mutations (`driver_count` of the SNV report's `genes`); not for copy
  number or SV.
- **`prism_report.xlsx`** has no per-gene count and, since 2026-12-12,
  no event tables; a per-gene count is not planned there.
- **A combined count** of SV, copy number and small variants per gene
  and tumor: none since 2026-12-05 (see Status).

### Background: the removed tables

`cohortReport.sh` used to write three per-gene count tables to
`prism_report.xlsx`: `gene_summary_HC`, `gene_summary_UnFilt` and
`gene_summary_by_class`, plus `data/gene_summary_all.csv`. They gave,
for each gene, the number of samples with each kind of event. They
were removed because they were hard to read and need more work. The
report now has no per-gene count over the cohort.

The removed code is in commit `bfac29b`, in
`scripts/cohortReport.R`: the section "gene summary"
(`make_events`, `make_gene_summary`), the `-p FRAC` option
(`--min-pct`) and the matching entries of `manifest_text` and
`glossary_text`.

What made the tables hard to read:

- 32 columns, with several counts of the same thing: `n_disruption`
  and `n_disruption_incl_weak`, `n_fusion` and
  `n_fusion_incl_unreported`, six breakend and breakpoint counts.
- Three tables for one question. HC and UnFilt differed only in
  whether a breakend at a breakpoint shared with another sample
  counts toward a disruption.
- `n_any` mixed event types of unequal weight (one missense mutation
  counts the same as a deep deletion) and left out LOH.
- Samples without a matched normal were counted with the others,
  although their mutation calls can include germline variants.
- One large copy number event puts every gene it covers into the
  table, so neighboring genes fill the top rows.
- A deep deletion that the copy number caller derives from a shared
  breakend was still counted in the HC table.
- The cutoff max(2, FRAC x samples) is 2 for any cohort under 60
  samples, so the table was long (thousands of genes).

To decide before bringing a table back:

- The question it answers, and for whom.
- Which events count, and whether each event type gets its own
  ranking instead of one combined count.
- How samples without a matched normal are counted.
- Whether copy number events are counted per gene or per region.
- One table, not three.

The table of the genes of interest with one row per gene and sample
(`genes_of_interest`) was removed at the same time;
`genes_of_interest_events`, which then listed the events of those
genes, was removed with the other event sheets on 2026-12-12.

## 2. Check resource settings on the next full run

**Status:** open. Check after the next run from FASTQ. 2026-12-05: the
cohort was rerun from FASTQ (2026-11-29 to 2026-11-30, 14 groups); its
trace in `out/pipeline_info/` can now be used for this check, which
has not been made yet.

History, before the rerun of 2026-11-29 (kept as the record; the
status above replaces it). Reviewed 2026-11-29: not possible yet. No
run since 2026-11-18;
`out/pipeline_info/` has only that resume's trace (already analyzed),
and the Nextflow work folders under
`/scratch/core001/bic/socci/Oncoanalyser/` were removed, so there is
nothing to resume. A rerun of one group from FASTQ (for example the
tumor-only group left out of the final resume for a data problem, once
that is fixed) would test
SAGE CPUs, ESVEE and PURPLE memory and the LINX visualiser time, but
not `queueSize` 200 or CPU contention, which need a cohort-size run.

The 2026-11-18 `conf/iris.config` ran in a resume of 2026-11-18,
which ran ESVEE and the steps after it for a few groups (results in
`docs/NF_SCRIPTING_INFO.md` sections 14 and 17), and in the full
rerun of 2026-11-29, whose trace is not yet checked. Not yet
checked:

- **SAGE somatic on `24 * task.attempt` CPUs.** Every SAGE somatic
  task was cached in the resume. On 12 CPUs it used 97% of them and
  took up to 5.3 h. Compare its realtime per group with the 12-CPU
  runs; about 1.7 times faster is expected.
- **`executor.queueSize = 200`.** The resume submitted 19 jobs. Look
  for submission errors in `.nextflow.log` (SLURM allows a burst of
  30 commands per user, then about 2 per second), and for queue waits
  (trace `duration` minus `realtime`) during alignment.
- **Unused CPUs, if cmobic_cpu fills.** VIRUSBREAKEND uses about 3 of
  its 12 CPUs and REDUX about 5 of 12. This did not matter at
  `queueSize` 50 (no queue waits over 2 min). If tasks now wait for
  CPUs, consider lowering their `cpus`.
- **ESVEE on 216 GB for a group larger than seen so far.** The two
  largest groups (918 M and 935 M prep BAM records) passed. A larger
  one may be killed at the prep BAM sort (exit 137) and retried on
  432 GB, which costs about 4 h. Check for ESVEE retries.
- **PURPLE on tumor-only samples** peaked at 69 to 73 GB of 96 GB.
  Check for a PURPLE retry on a sample with a larger somatic VCF.

Optional change, not applied: LINX visualiser on 12 CPUs
(`withName: '.*:LINX_PLOTTING:LINX_VISUALISER' { cpus = 12 }`). It
keeps 0.93 of its 6 CPUs busy and ORANGE waits for it; one group took
58 min. Decide after seeing its times in the next run.

How to check: join `out/pipeline_info/execution_trace_*.txt` with
`sacct` on `native_id` (`ReqCPUS`, `ReqMem`, `Elapsed`, `TotalCPU`,
`State`, `QOS`). Use the trace's `peak_rss` for memory, not `sacct`
MaxRSS (section 17).
