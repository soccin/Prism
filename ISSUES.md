# Issues

Open work on Prism. Add new items at the end.

## 1. Revisit the gene summary table in prism_report

**Status:** mostly addressed by `scripts/svCnvReport.R` (2026-11-25);
reviewed 2026-11-29. Open: small variants and the pipeline driver
count, and whether `prism_report.xlsx` gets a per-gene table again
(see "What is still open" below).

### Where the per-gene count is now

Sheet `genes` of `res/prism/sv_cnv/prism_sv_cnv_report.xlsx` is a
per-gene count over the cohort: one row per gene, every count a number
of distinct tumors, built from sheet `gene_by_tumor`
(`docs/SV_CNV_REPORT.md` sections 5 and 6). The points to decide,
listed further below, against that sheet:

| Point to decide | State in sheet `genes` |
|---|---|
| The question and for whom | Decided: which genes are altered by an SV or a copy number record, in how many tumors |
| Which events count; one ranking per type | Decided: disruption, fusion of two different genes, AMP, PARTIAL_AMP, DEL, LOH. One combined count (`tumors_all_altered`, `tumors_hc_altered`) and one column per kind. Small variants are not counted (`SV_CNV_ISSUES.md` 2.10) |
| Samples without a matched normal | Partly: `has_normal` column; counts are not split by it (`SV_CNV_ISSUES.md` 1.7) |
| Copy number per gene or per region | Deferred to the Prism CNV report (`SV_CNV_ISSUES.md` 1.1, 1.4, 1.5). ORANGE reports panel genes only, so neighboring genes do not fill the top rows for now |
| One table, not three | Done |

Of the problems listed below, sheet `genes` removes the duplicate
counts, the three tables, the missing LOH and the neighboring genes of
a large copy number event. Still present, each tracked in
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

- **Small variants.** The old tables counted mutations, truncating
  variants, hotspots and biallelic calls; sheet `genes` does not. The
  data exist: `res/prism/cohort/data/somatic_variants.csv` (PASS
  coding variants, report of 2026-12-05 on the second run: 2,688 in
  2,299 genes, 103 REPORTED). 2,210 of the 2,688 are in the 6 tumors
  without a matched normal (934 in one cell line), so the rule for those tumors decides
  what a mutation count means. To decide before adding them to
  `gene_by_tumor` and `genes`:
  - which variants count: all PASS coding, REPORTED only, or
    truncating and hotspot;
  - whether a mutation makes a gene altered (changes
    `tumors_all_altered`) or gets its own count column only;
  - how tumors without a matched normal are counted: with the others,
    in split columns, or left out.
- **Pipeline driver count** (`n_pipeline_driver` in the old tables,
  from `drivers.csv`): not in sheet `genes`.
- **`prism_report.xlsx`** still has no per-gene count. Decide whether a
  table returns there or the cohort report points to sheet `genes`.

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
`genes_of_interest_events` lists the events of those genes.

## 2. Check resource settings on the next full run

**Status:** open. Check after the next run from FASTQ. 2026-12-05: the
cohort was rerun from FASTQ (2026-11-29 to 2026-11-30, 14 groups); its
trace in `out/pipeline_info/` can now be used for this check, which
has not been made yet.

Reviewed 2026-11-29: not possible yet. No run since 2026-11-18;
`out/pipeline_info/` has only that resume's trace (already analyzed),
and the Nextflow work folders under
`/scratch/core001/bic/socci/Oncoanalyser/` were removed, so there is
nothing to resume. A rerun of one group from FASTQ (for example the
tumor-only group left out of the final resume for a data problem, once
that is fixed) would test
SAGE CPUs, ESVEE and PURPLE memory and the LINX visualiser time, but
not `queueSize` 200 or CPU contention, which need a cohort-size run.

The 2026-11-18 `conf/iris.config` has so far run only in a resume,
which ran ESVEE and the steps after it for a few groups. Results are
in `docs/NF_SCRIPTING_INFO.md` sections 14 and 17. Not yet tested:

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
