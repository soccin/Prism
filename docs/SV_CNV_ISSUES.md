# Unified SV + CNV report: issues, limits and points to revisit

Written while building `scripts/svCnvReport.R` (2026-11-25). That
report, the unified SV + CNV report, was removed on 2026-12-05 (user
decision): the script and its description (`SV_CNV_REPORT.md`) are in
the git history before that date. Combining SV and copy number by gene
is left to the cohort reports that will replace the current ones;
section 2 stays as the record of what such a report has to handle.

Section 1 holds the shortcomings of the ORANGE copy number data, which
the unified report used, and so the points a Prism CNV report had to
address. The Prism CNV report (`scripts/prismCnvReport.R`,
`CNV_REPORT.md` section 5, 2026-12-05) addresses some of them; the
column "Status" and a closing line in each issue say which.

In sections 1 and 2, "the report" and "the script", and the sheets
and columns `records`, `genes`, `gene_by_tumor`, `cnv_types`,
`tumors_hc_altered`, `bounds_cnv`, `copy_number`,
`arm_mean_copy_number` and `cnv_transcripts`, are those of the
removed unified report, written in the present tense as they were
when it existed. Only the lines that name the Prism CNV report
describe current code.

Numbers are from the run of 2026-11-25, the first pipeline run of the
cohort (14 tumors, 5 without a matched normal), except in the lines on
the Prism CNV report. The cohort was later run again from FASTQ (14
tumors, 6 without a matched normal; reports of 2026-12-05). The
measurements of the first run were not redone; the issues concern the
method and still apply.

Each issue says what was seen, why it matters, and what to do about it.

| # | Issue | Affects (in the removed unified report) | Status |
|---|---|---|---|
| 1.1 | Copy number is reported only for panel genes, and only some kinds per gene | every copy number count | addressed by the Prism CNV report |
| 1.2 | Pseudoautosomal genes in male tumors: copy number and amplification (CRLF2) | the second gene of sheet `genes` | decided: left out |
| 1.3 | Deletions on chrX in male tumors | chrX DEL records | partly: marked, no rule per sex |
| 1.4 | No row for a gain or loss without a reported panel gene | sheet `records` | open: no segment events yet |
| 1.5 | The segment of an AMP, PARTIAL_AMP or LOH record is not the event's extent | CNV rows | open: no segment events yet |
| 1.6 | One type per gene; HET_DEL never reported | `cnv_types` | addressed by the Prism CNV report |
| 1.7 | Most copy number records are in tumors without a normal | all copy number counts | partly: counts with a normal |
| 1.8 | PURPLE drops deletions without SV support in some tumors | DEL counts | addressed: a column |
| 1.9 | Copy number records have no confidence tier | `tumors_hc_altered` | open |
| 1.10 | Arm records: median reported, mean used | ARM rows | addressed: both given |
| 1.11 | Two transcripts of one gene | `gene_by_tumor` | decided: one row per transcript |
| 2.1 | An SV row sits at its start breakend only | sheet `records` | decided |
| 2.2 | Segment ends bounded only by events that are not high confidence | the SV rule | SV rule |
| 2.3 | Sheet `genes` has no tumor-count cutoff | sheet `genes` | decided |
| 2.4 | All PASS against high confidence: a large gap | altered counts | SV rule |
| 2.5 | Large genes lead the altered list | reading sheet `genes` | analysis |
| 2.6 | Disruption and copy number of one gene in one tumor | meaning of altered | analysis |
| 2.7 | Segment ends with several events, or with no event | the links | this report |
| 2.8 | Breakends that are not on a segment boundary, and the reverse | the links | Prism CNV |
| 2.9 | The report depends on two other reports being current | running it | this report |
| 2.10 | Small variants are not in the altered count | meaning of altered | later |
| 2.11 | Same-gene fusions and at-breakend genes are not altered | meaning of altered | decided |

## 1. Limits of the ORANGE copy number data

### 1.1 Copy number is reported only for panel genes, and only some kinds per gene

PURPLE makes copy number driver rows only for the 514 genes of the
driver gene panel, and reports a kind only when the panel says so for
the gene. In this panel 203 genes can have a reported amplification,
303 a reported deletion, 10 a reported LOH, none a reported
heterozygous deletion, and 17 none of these.

SV events name 7,985 genes. Sheet `genes` has 8,249 genes, 263 of them
on the panel, and 63 with any copy number count above 0. A copy number
count is empty for a gene outside the panel, and for a panel gene whose
kind the panel does not report; empty means not assessed.

Effect: the two halves of `tumors_all_altered` are not measured on the
same genes. A gene outside the panel can only be altered by an SV. Two
genes can be compared on the altered count only if their empty columns
match.

For the Prism CNV report: decide the gene set (every gene of
`cnv.gene.tsv`, about 39,000 per tumor, is measured) and the rule for
each kind, so that every gene has every count.

**Prism CNV report (2026-12-05):** `all_events` has every gene of
`cnv.gene.tsv`, every kind, by PURPLE's own rules (user decision).
Sheet `genes` counts AMP and DEL of protein-coding genes only (user
decision); its counts are 0, never empty.

### 1.2 Pseudoautosomal genes in male tumors: copy number and amplification (CRLF2)

**Decision (2026-12-05).** Hartwig has not addressed the problem
described below, so Prism applies its own filter: the copy number
records of every gene with any base of any transcript in PAR1 or PAR2
(GRCh38: chrX and chrY 10,001 to 2,781,479; chrX 155,701,383 to
156,030,895, chrY 56,887,903 to 57,217,415) are left out, in every
sample, male or female, because they cannot be called reliably at this
time. On the driver panel these genes are CRLF2 and PPP2R3B; 40 genes
in all (PURPLE's gene table). Where:

- `orangeCnvReport.R`: somatic and germline gain/deletion records,
  after the checks against the PURPLE files; column `par_gene` on sheet
  `driver_gene_panel`; rule and counts on sheet `about` (`par_genes`).
  Arm records are kept.
- `prismCnvReport.R`: every row of these genes, after the check against
  PURPLE's catalog; rule and count on sheet `about` (`par_genes`). Arm
  rows are kept. (The unified report, removed since, left their copy
  number counts empty.)
- `cohortReport.R` (until 2026-12-12): rows of these genes in
  `gene_cn` (and so in `genes_of_interest_events`), and their AMP,
  PARTIAL_AMP, DEL, HET_DEL, LOH and germline copy number rows in
  `drivers`. Those sheets were removed on 2026-12-12 (user decision of
  2026-12-11); the cohort report has no copy number rows now.

This is a filter, an exception to the rule of keeping every record. The
dropped records are not listed in the reports. The ORANGE PDF reports
of the pipeline still show them. The account below, from the run of
2026-11-25, explains the problem and stays as the record of why.

CRLF2 is in pseudoautosomal region 1 (PAR1, chrX up to 2,781,479 on
GRCh38), where a male has two copies. It has an AMP record in 5 tumors
and is the second gene of sheet `genes` by `tumors_hc_altered`. All
five records were made with the halved chrX threshold; with the
unhalved threshold PURPLE would make none of them. Two of the five
tumors show no gain; two have a depth gain next to the gene that this
data cannot resolve. Investigated 2026-11-25, rechecked 2026-11-26.

**What the tools do** (source at the run's tags: PURPLE 4.4, COBALT 3.0,
AMBER 4.3).

- The PAR coordinates are used in one place, AMBER's sex determination
  (`AmberGender`). Nothing that sets copy number uses them.
- PURPLE's expected germline ratio is one number per chromosome: 0.5 for
  all of chrX and chrY in a male (`CobaltChromosomes.typicalRatio`).
  The copy number formula uses it (`PurityAdjuster`), so the normal
  cells of a male are given one copy of a PAR gene.
- COBALT normalizes the reference ratio of chrX to haploid in a male,
  with no PAR exception (`DiploidNormaliser`; stated in the PURPLE
  README).
- BAF is not used on chrX in a male, PAR included
  (`ObservedRegionFactory`), so the minor allele copy number there is
  always 0.
- The amplification threshold is halved for a chrX gene when AMBER
  calls the tumor male (`AmplificationDrivers`; `DriverCatalog.md`:
  "for genes on chrX for males 1.5x sample ploidy is used"). No PAR
  exception.

**Newer versions.** The same files at purple-v4.5-beta.5,
cobalt-v3.1-beta.1 and master of 2026-11-18 (commit 405f0b4) differ only
in ways that do not touch this. The release notes up to those tags do
not mention it. The hmftools and oncoanalyser issue trackers have no
report of it. In hmftools issue 339 (2022) Hartwig states that the PAR
was left out of the BAF data on purpose.

**What the depth data show.** chrY PAR1 has no COBALT window in any
sample: all PAR1 reads are on chrX. In the 5 male normals with one sex
call the median raw reference ratio is 0.95 to 1.04 over chrX PAR1 and
0.46 to 0.51 just outside it (2.78 to 3.2 Mb). The data show two
copies; the model assumes one.

**Three outcomes for a PAR gene in a male tumor.**

| Case | What PURPLE does | Copy number |
|---|---|---|
| No matched normal | formula with one germline copy | too high by 1/purity - 1 (4.6 copies at purity 0.18) |
| Matched normal, an SV at an end of the PAR segment | the reference ratio there (about 1) reads as a germline amplification; copy number from the tumor and normal ratios (method `NON_DIPLOID`), or the value of a neighboring segment extended over it (`ExtendRegion`) | about right for its own segment; not when a neighbor's value is used |
| Matched normal, no SV | PAR1 is merged into the chrX segment next to it | too low: the value of chrX outside PAR |

**CRLF2 in the 9 tumors PURPLE calls male.** "Two germline copies" is
(2r/f - 2(1 - p))/p, with r the median COBALT tumor ratio of the 19 to
21 windows over the gene, f PURPLE's normFactor and p its purity.

| Tumor | Normal | Purity | Ploidy | PURPLE | How PURPLE got it | Two germline copies | Over ploidy | AMP |
|---|---|---|---|---|---|---|---|---|
| 1 | yes | 0.20 | 3.40 | 8.60 | own segment, tumor and normal ratios | 7.7 | 2.3 | yes |
| 2 | yes | 0.46 | 3.65 | 6.11 | mean of the two neighboring segments | 7.9 | 2.2 | yes |
| 3 | yes | 0.21 | 4.65 | 11.29 | value of the next segment, extended over the gene | 7.8 | 1.7 | yes |
| 4 | no | 0.18 | 2.94 | 7.64 | one germline copy | 3.0 | 1.0 | yes |
| 5, cell line | no | 0.52 | 1.90 | 2.88 | one germline copy | 1.7 | 0.9 | yes |
| 6, cell line | no | 0.53 | 1.96 | 2.15 | one germline copy | 1.2 | 0.6 | no |
| 7 | yes | 0.37 | 2.00 | 1.90 | merged into chrX outside PAR | 2.0 | 1.0 | no |
| 8 | yes | 0.29 | 1.98 | 1.48 | merged into chrX outside PAR | 2.3 | 1.1 | no |
| 9 | yes | 0.21 | 3.20 | 5.22 | inferred from SVs | 8.7 | 2.7 | no |

- With the unhalved threshold (3 times ploidy: 10.2, 10.95, 13.95,
  8.82, 5.7 for tumors 1 to 5) none of the five AMP records would be
  made. In tumors 1 to 3 PURPLE's own value is on the right basis
  (`minRegionMethod` NON_DIPLOID, measured against the normal) and is
  below it; the call comes from the halved threshold alone. In tumors
  4 and 5 the value is inflated and the threshold halved, and the call
  needs both.
- Tumors 4 and 5 show no gain at the gene. CRLF2 depth is 1.00 and
  0.95 of the genome average.
- The gene-only value in the table is one of several estimates. With
  the tumor/reference ratio in place of the tumor ratio it is 10.1,
  6.4 and 7.8 for tumors 1 to 3. In tumor 2 the tumor's own normal has
  a reference ratio of 1.14 over the gene, which is why 7.9 is above
  PURPLE's 6.11.
- PURPLE also writes an AMP row (REPORTED, likelihood 0) for a
  candidate above 0.85 times the threshold
  (`DRIVER_AMPLIFICATION_CANDIDATE_PLOIDY_RATIO`), and this report
  counts such rows. Unhalved, that is 8.67 for tumor 1: PURPLE's 8.60
  is 0.07 below it and the tumor/reference estimate (10.1) is above
  it. Tumor 1 is borderline; the other four are not.
- Tumor 2: a gain over all of PAR1, about 6 to 7 copies to 2.33 Mb
  (PURPLE segments 6.46 and 6.11) and about 5 from there to the PAR1
  end, where PURPLE reports the value of the segment outside PAR1
  (3.08). Not focal.
- Tumor 1: a gain over all of PAR1, 7.1 to 9.0 copies to 2.26 Mb
  (PURPLE segments) and 6.5 to 7.3 from there to the PAR1 end (PURPLE
  reports 2.87, the value outside PAR1). CRLF2 is at 7.7 to 10.1 by
  the estimates above, against a threshold of 10.2. The bins from 1.35
  to 1.55 Mb are at 10 to 11. The quartiles of the gene's windows span
  5 to 11 copies.
- Tumor 3: PAR1 is mostly at 4.4 to 5.4 copies (`segment.tsv`,
  `refNormalisedCopyNumber`; ploidy 4.65). The gain is two raw
  segments, 1,197,001-1,552,440 (11.29) and 1,552,441-1,694,000 (9.19),
  about 500 kb, with a 50 kb bin peak of 15.5 at 1.45 Mb. The first
  starts 6.5 kb inside CRLF2 with support NONE (depth only), and its
  other end is a BND. PURPLE extended its value over 685,890-1,197,000
  (own value 4.47), so the reported 11.29 is the value of the stretch
  next to the gene; the gene's windows give 7.8. A second raised stretch
  is at 2,590,001-2,781,000 (8.33).
- Tumor 9 has discordant sex calls (issue 1.3). AMBER calls it female,
  so its threshold is not halved. It is the tumor with a CRLF2 fusion
  (KLHL18_CRLF2), which this issue does not affect. The fusion is a
  weak call: the SV event has no flag (high confidence) but only 4
  tumor fragments, all split reads (tumor AF 0.03, `PURPLE_AF` 0.07,
  junction copy number 0.39), and LINX does not report it (`reported` FALSE,
  `reportableReasons` PRE_GENE_DISTANCE), so it is not in the ORANGE
  report. The breakend is 106.5 kb upstream of CRLF2. LINX names CRLF2
  there because it is the 3' gene of an ENHANCER_KNOWN_PAIR
  (IGH_CRLF2), which widens its upstream window to 250 kb
  (`SpecialFusions.getSpecificPreGeneDistances`); the fusion itself is
  PROMISCUOUS_3, for which the reportable limit is 10 kb
  (`FusionReportability.getMaxUpstreamDistance`,
  `MAX_UPSTREAM_DISTANCE_OTHER`).
- Check of the formula: in 5 of the 8 male tumors with one sex call,
  PAR1 copy number with two germline copies is within 0.5 of chrX
  outside PAR1 plus chrY (PURPLE, window-weighted). In tumors 1 to 3 it
  is 1.8 to 2.2 higher.
- A depth excess at chrX 1.21 to 1.65 Mb, the stretch upstream of
  CRLF2, relative to the rest of PAR1 (0.25 to 1.10 and 1.75 to 2.75
  Mb; ratio of medians): 1.10 or more in the tumor ratio of 6 of the 14
  tumors of both sexes, and 1.16 to 1.50 in the raw reference ratio of
  4 of the 9 normals (1.01 to 1.08 in the other 5). So raised depth
  there can be germline or a property of the region. In tumor 2 the
  normal has it (1.16; tumor 1.22). In tumors 1 and 3 the normal does
  not (1.03, 1.01; tumor 1.19, 1.47), so there it is specific to the
  tumor sample; whether it is a somatic gain is open.

**Other effects, not measured in this run.**

- PPP2R3B is the other panel gene in PAR1 (deletion reported). In a
  male tumor without a normal a homozygous deletion would read as
  1/purity - 1 copies and be missed below purity 0.67.
- No panel gene is in PAR2 (chrX from 155,701,383).
- Variant copy number of a small variant in a PAR gene of a male tumor
  also uses one germline copy (`PurityAdjuster.purityAdjustedVAF`). One
  cell line has a reported CRLF2 mutation.
- The fitted purity of the three cell lines is 0.49 to 0.53. A cell
  line has no normal cells, so every copy number of the cell lines
  needs a separate check.

**State of this report (2026-11-25, before the decision above).** The
5 AMP records were counted, and CRLF2 had `tumors_all_altered` of 6 (5
AMP, 1 fusion). Since 2026-12-05 the AMP records are left out; the
fusion is kept.

Plan written before the decision, for the Prism CNV report; replaced
for now by leaving the records out:

- mark every record in PAR1 or PAR2, and keep it;
- for a male tumor, compute PAR copy number with two germline copies
  from the COBALT ratios and show it next to PURPLE's value;
- apply the unhalved ratio in the PAR, and record the sex call used;
- treat tumors without a normal and low purity as the cases with the
  largest error.

Checked on 2026-11-26:

- Priestley et al. 2019 (Nature 575:210), Supplementary Information,
  agrees with the code: the reference ratio is normalized to "haploid
  for sex chromosomes in males", and unknown segments get copy number
  "1 for male allosomes". The paper and this supplement do not mention
  the PAR.
- ASCAT (master, `ascat.runAscat.R`, `diploidprobes_fixnonPAR`) treats
  the PAR as diploid in a male when `genomeVersion` is given: a chrX
  segment counts as haploid only if more than 50% of it is in the
  non-PAR region (hg38 2,781,480-155,701,382). So one other caller
  models the region. Not run on this cohort. Limits, checked
  2026-11-27 in v3.2.0 and master:
  - `genomeVersion` is NULL by default in `ascat.loadData`; without it
    all of chrX in a male is haploid, as in PURPLE;
  - the purity search cannot return a fit below 0.2 (`MINRHO` in
    `runASCAT`, fixed in code; `min_purity` sets only the search
    grid). Tumors 1 and 3 are at 0.20 and 0.21, with PURPLE ranges
    down to 0.17 and 0.19, so ASCAT could not show a lower purity;
  - with purity and ploidy given (`rho_manual`, `psi_manual`, which
    bypass the floor) and gamma 1 (required for sequencing), its total
    copy number is the formula above applied to the tumor/normal
    ratio. That is the tumor/reference variant (10.1, 6.4, 7.8), not a
    new estimate. It also gives allele-specific copy number in PAR1
    from unphased BAF;
  - its README recommends Battenberg for WGS and says PAR results
    "should carefully be interpreted" because of platform resolution.
- Battenberg (v3.0.0), checked 2026-11-27, has no PAR1 row in the
  final tables of a male. The phased fit runs on the PAR rows of chrX
  only (`parse.imputeinfofile`, `is_par`; the hg38 PAR1 row ends at
  2.70 Mb), with two germline copies. Then `callChrXsubclones`
  replaces every chrX row of `_copynumber.txt` and
  `_copynumber_extended.txt` with LogR-only segments of the non-PAR
  region. The developers state that only the non-PAR region is
  reported (issue 117); `battenberg()` has no switch for it. The
  first-pass file `_copynumber_1.txt` and `.BAFsegmented.txt` keep
  the phased PAR1 fit. The non-PAR filter ends at the end of PAR2, so
  PAR2 is called with one germline copy (issue 176, open). The purity
  search starts at 0.1 (`min_rho`, settable). The tumor-only mode
  (`cell_line`) drops chrX and fixes purity near 1. A run would add
  an independent purity and phased BAF in PAR1. Not run; not
  installed.
- Allele balance in PAR1 is recorded and not used. AMBER writes
  heterozygous sites there for a male tumor with a normal: 1,100 and
  1,644 in tumors 1 and 3, of which 87 and 109 are at chrX 1.1 to 1.3
  Mb (3 and 0 inside CRLF2). Every PAR1 segment of these two tumors
  has `bafCount` 0 in `purple.cnv.somatic.tsv`. Expected tumor BAF at
  purity 0.20 for 9 copies: 0.71 as 8+1, 0.53 as 5+4. So BAF can
  support an unbalanced gain and cannot exclude a balanced one.
  - Examined 2026-11-27 for tumors 1 to 3 (unphased). Shift = sqrt(mean((tumorBAF - 0.5)^2) -
    mean(0.25 / tumorDepth)) over the AMBER sites of a region. Noise
    floor = the same in PAR1-sized autosomal windows that PURPLE calls
    balanced (major minus minor allele copy number under 0.3): median
    0.042, 0.045 and 0.044 for tumors 1, 2 and 3.
  - All of PAR1: 0.060, 0.140 and 0.052 (1,100, 872 and 1,644 sites).
    CRLF2 +/- 100 kb: 0.067, 0.128 and 0.058 (93, 73 and 122 sites;
    bootstrap upper limits 0.084, 0.141 and 0.070). chrX 1.35 to 1.55
    Mb: 0.044, 0.128 and 0.054.
  - Tumor 2 has a clear allelic imbalance over all of PAR1, the same
    at CRLF2 as elsewhere. Tumor 1 has a small one (0.060 against a
    floor of 0.042; noise adds in squares, so about 0.043 real).
    Tumor 3 is borderline (0.052 against 0.044). In tumors 1 and 3 an
    8+1 or 7+2 state (shift about 0.2 and 0.15) is excluded; a 5+4
    (0.03) or 6+4 (0.06) state is not. At CRLF2 the shift equals the
    rest of PAR1 in all three and no region is higher than the rest;
    in tumor 1 the 1.35 to 1.55 Mb stretch is lower (0.044 against
    0.060).
  - Recomputed by an independent checker to 0.001. Its caveats: the
    control windows are mostly not wholly inside balanced segments
    (floor confirmed per site at matched depth: 0.043, 0.042, 0.038);
    bootstrap intervals ignore correlation between neighboring
    sites; in tumor 3 the measure barely separates PURPLE's balanced
    and imbalanced windows (0.044 against 0.047).
  - The normal sample is no control for this: AMBER keeps only sites
    with normal BAF near 0.5, which truncates its distribution.
- Other SV events near CRLF2: no event of the SV table (somatic), of
  any FILTER value, has a breakend inside the gene. Germline SV calls
  inside it exist and are not part of this report. Four tumors have PASS
  translocation breakends within 350 kb of it (chrX 840,490-1,562,723;
  6, 3, 3 and 1 events; 1, 2, 1 and 1 of them high confidence).

Not checked: Hartwig's internal tracker (tickets named AUS-n in the
release notes); the methods of any oncoanalyser paper on sex
chromosomes; callers other than ASCAT and Battenberg; whether the
reference FASTA
masks the chrY PAR (inferred from zero COBALT windows there).

### 1.3 Deletions on chrX in male tumors

PURPLE calls a deletion when the lowest copy number of the gene is
below 0.5, on every chromosome. A male tumor has one copy of chrX
outside the pseudoautosomal regions, so one lost copy is a deletion
there, and two are needed in a female tumor. 14 of the 67 CNV rows are
on chrX: 5 AMP (issue 1.2) and 9 DEL, 6 of the DEL rows in male tumors.

One group has discordant sex calls (COBALT male, AMBER female;
`CNV_REPORT.md`, section 4.5). PURPLE's amplification rule uses the
AMBER call.

For the Prism CNV report: record the sex call used for each tumor next
to every chrX and chrY record, and decide the rule per sex.

**Prism CNV report (2026-12-05):** both sex calls are on every row, and
`male_sex_chromosome` marks chrX and chrY rows of tumors AMBER calls
male. The rules are PURPLE's, unchanged, so in those tumors every gene
there that is not DEL gets LOH, and one lost copy is a DEL. No rule per
sex yet.

**Both CNV reports (2026-12-11, user decision):** the chrX and chrY
records, genes and arms, of tumors without a matched normal are left
out, because their sex is called from the tumor alone
(`CNV_REPORT.md` 3.7). The chrX and chrY rows that remain, and so every
`male_sex_chromosome` row, are of tumors with a normal. On this run
that leaves 1 ORANGE somatic record on chrX (8 left out) and 11,453
`male_sex_chromosome` rows in the Prism report (18,186 before).

### 1.4 No row for a gain or loss without a reported panel gene

A CNV row exists only where ORANGE has a gene record. PURPLE's
`cnv.somatic.tsv` has 36,562 segments over the cohort; the report has
67. A focal gain or loss that holds no reported panel gene is not in
sheet `records`, and an SV that bounds it has an empty `bounds_cnv`.

Effect: an empty `bounds_cnv` does not mean the event changes no copy
number. Every PASS breakend is at a segment boundary in 22,129 of
22,361 cases (issue 2.8).

For the Prism CNV report: the coordinate level should come from the
segments, with a stated rule for which segments are gains and losses.

**Prism CNV report (2026-12-05):** not addressed; it works by gene. A
gene row gives the segment at the gene's minimum (`min_region_*`).

### 1.5 The segment of an AMP, PARTIAL_AMP or LOH record is not the event's extent

ORANGE gives each gene record one segment: the one with the lowest copy
number in the gene. For a DEL that is the deleted segment. For an AMP
or PARTIAL_AMP it is the least amplified part of the gene, and the
amplified region can span more segments on either side. For an LOH it
is the segment with the lowest total copy number, while LOH is called
on the minor allele copy number, so the segment need not be the LOH
region.

The segment is larger than the gene in 73 of the 82 records (median
1.3 Mb, largest 22 Mb), so `start` and `end` of a CNV row are not the
gene's position either.

Effect: `start_event` and `end_event` of an AMP row are the events at
the ends of that one segment, not at the ends of the amplification.

For the Prism CNV report: merge adjacent segments of one event by a
stated rule, and give the event its own bounds.

**Prism CNV report (2026-12-05):** not addressed. One large event puts
every gene it covers into sheet `genes`, so neighboring genes share
their counts.

### 1.6 One type per gene; HET_DEL never reported

PURPLE looks for amplifications first, then deletions, and ORANGE lists
the driver catalog rows that are reported, so a gene has one record
type per tumor and transcript (`CNV_REPORT.md`, section 4.1). In this
run no gene has two types in one tumor.

HET_DEL is reported for no gene of this panel, so a one-copy loss of a
tumor suppressor is not in the report. If a later panel reports it, the
script stops: whether HET_DEL makes a gene altered has not been
decided.

**Prism CNV report (2026-12-05):** one row per type, from PURPLE's two
rule sets (an amplification type and a deletion type can both be
present, as PURPLE's catalog has them); HET_DEL is in `all_events` for
every gene. `events_hc` and `genes` have AMP and DEL only (user
decision).

### 1.7 Most copy number records are in tumors without a normal

48 of the 67 CNV rows and 58 of the 80 gene and tumor pairs are in the
5 tumors without a matched normal; 4 of the 14 tumors have no CNV row.
One tumor has 18 rows. The tumor-only groups include cell lines.

Effect: a count such as `tumors_DEL` is carried by a few tumors, and by
the group of tumors whose copy number fit has no normal to lean on.
`has_normal` is a column on every sheet with tumors; the cohort counts
do not split by it.

For the Prism CNV report: consider counts split by `has_normal`, or
PURPLE's QC status as a column.

**Prism CNV report (2026-12-05):** sheet `genes` gives, per gene,
`with_normal` as `n/m`: n of the m tumors with AMP or DEL have a
matched normal (the user found separate `_with_normal` columns
unreadable). `has_normal` and `purple_qc_status` are on every event
row. On this run 2,375 of the 2,652 rows of `events_hc` were from
the 6 tumors without a normal.

**Both CNV reports (2026-12-11, user decision):** the chrX and chrY
records of tumors without a normal are left out (`CNV_REPORT.md` 3.7);
their autosomal records are kept. After that, 2,339 of the 2,616 rows
of `events_hc` are from these 6 tumors.

### 1.8 PURPLE drops deletions without SV support in some tumors

With QC status `WARN_DELETED_GENES` or high copy number noise PURPLE
keeps a deletion or LOH only if SVs support both ends of the segment,
or the segment is under 10 Mb with an SV at one end and a centromere
or telomere at the other; with
`WARN_HIGH_COPY_NUMBER_NOISE` an amplification needs an SV at one end
(`CNV_REPORT.md`, section 2). The rule is applied per tumor, so the
same deletion can be reported in one tumor and not in another.

Effect: 19 of the 67 CNV rows have an end without an SV event. In the
tumors under that rule, rows of that kind are absent by construction,
so counts are not comparable across tumors. It also makes the link of
section 4 of `SV_CNV_REPORT.md` (removed with the unified report) look
more complete than it is in general.

**Prism CNV report (2026-12-05):** in `all_events` the rule is not
applied; column `purple_qc_rule` says for every row whether it applies
and is met. `events_hc` and `genes` apply it (user decision).

### 1.9 Copy number records have no confidence tier

`tumors_hc_altered` uses high-confidence SV events and every copy
number record. A deletion counts in the high-confidence column even
when both its ends are events that are not high confidence (issue 2.2).

For the Prism CNV report: decide whether a copy number record gets a
tier, and from what (PURPLE QC status, window count, support of the
ends).

**Prism CNV report (2026-12-05):** no tier. The inputs of one are
columns: `purple_qc_rule`, `depth_window_count`, the support of the
minimum region's ends.

### 1.10 Arm records: median reported, mean used

ORANGE decides an arm gain or loss on the mean copy number and writes
the median as `copyNumber` (`CNV_REPORT.md`, section 4.4). The report
carries both (`copy_number`, `arm_mean_copy_number`).

65 of the 144 ARM rows are in the 5 tumors without a normal. The
expected ploidy of an arm of chrX or chrY depends on the sex call
(issue 1.3). Arm records name no gene, so they are in sheet `records`
only and take no part in the gene counts: a gene lost with a whole arm
is not altered by this report's rule unless ORANGE also has a gene
record.

**Prism CNV report (2026-12-05):** sheet `arms` has every arm with its
mean and median and ORANGE's call on the mean. A gene on a lost arm has
its own gene row there.

### 1.11 Two transcripts of one gene

The panel reports a second transcript for some genes. CDKN2A has two
records in each of 2 tumors (82 records, 80 gene and tumor pairs). The
report keeps one row per gene and tumor and lists the transcripts in
`cnv_transcripts`; copy numbers are the lowest and highest over the
records.

For the Prism CNV report: decide whether the unit is the gene or the
transcript.

**Prism CNV report (2026-12-05):** one row per `cnv.gene.tsv` row
(gene and transcript; only CDKN2A has a second transcript); sheet
`genes` counts a gene once per tumor.

## 2. Issues of the unified report

The unified report was removed on 2026-12-05. These issues are kept
for the report that will combine SV and copy number again.

### 2.1 An SV row sits at its start breakend only

An event is one row. 6,249 of the 12,216 events are translocations with
the end breakend on another chromosome (`chrom2`, `pos2`). Filtering
sheet `records` to a region finds an event only by its start breakend.

To see everything at a locus, filter `chrom` and `start`, then `chrom2`
and `pos2`, and for same-chromosome events `end`.

Decided (user, 2026-11-25): no second sheet with one row per breakend.
Readers of SV tables know the two-chromosome layout. If region filters
become a problem, add one column holding `chrom1:chrom2` for substring
search.

### 2.2 Segment ends bounded only by events that are not high confidence

115 segment ends have SV support and all are linked to a PASS event; 43
of them only to events that are not high confidence. 34 of the 67 CNV
rows have such an end, and for 18 rows no linked end has a
high-confidence event.

The 43 events carry these flags (an event can have several):
`flag_linx_artifact` 18, `flag_region` 18, `flag_other_patients` 13,
`flag_population` 6, `flag_own_normal` 0.

Effect: an event that sits exactly at a copy number change PURPLE
reports is flagged as a likely artifact by the SV rule. One of the two
is wrong for that event, or the flag is too broad. This is evidence for
the open points of `SV_REPORT.md`, sections 6.7 and 12. The report shows both
and changes neither.

Caution: a breakend at a segment boundary is not itself evidence. PURPLE
puts a boundary at almost every PASS breakend (issue 2.8). The
evidence is the reported copy number change across it.

### 2.3 Sheet `genes` has no tumor-count cutoff

Decided (user, 2026-11-25): the sheet lists every gene with a record,
8,249 genes. An earlier rule kept a gene with 2 or more tumors in any
count (2,484 genes); with 14 tumors that may be too strict. A gene
filter is still needed and is not chosen yet.

3,126 of the 8,249 genes are altered in no tumor: they are only at or
near a breakend. To read altered genes, filter `tumors_all_altered`
(5,123 genes at 1 or more, 1,450 at 2 or more) or `tumors_hc_altered`
(338 genes at 2 or more).

The SV report's own `genes` sheet still keeps genes with 2 or more
tumors in a count; the two sheets now differ in that.

### 2.4 All PASS against high confidence: a large gap

1,450 genes are altered in 2 or more tumors over all PASS events, 338
over high-confidence events. 7,402 rows of `gene_by_tumor` are altered
over all PASS events and 2,826 over high-confidence events. Which
number is closer to the truth depends on the SV rule, whose open points
are in `SV_REPORT.md`, sections 6.7 and 12.

### 2.5 Large genes lead the altered list

The top of sheet `genes` is mostly genes of several hundred kilobases
or more (for example WWOX, PTPRD, CSMD1, ERBB4, MACROD2, DIAPH2). A
count of tumors with a disrupting breakend grows with gene length, and
several of these genes are at known common fragile sites (gene sizes
and fragile sites are from the literature, not checked in this run).
The report does not correct for length and does not mark fragile
sites.

For analysis: a length-adjusted measure, or a fragile-site column,
before reading the order of the sheet as a ranking.

### 2.6 Disruption and copy number of one gene in one tumor

In 19 gene and tumor pairs the gene has a copy number record and is
also disrupted by an SV or in a fusion (18 disrupted: 13 DEL, 4
PARTIAL_AMP, 1 AMP). The pair counts once. The report does not say
whether the two are one event: a deletion whose breakend is inside the
gene is listed as a DEL record, a disruption, and a bounding event.

61 pairs are altered by copy number only, and for 59 of those no SV
names the gene; all have bounding events.

### 2.7 Segment ends with several events, or with no event

One segment end is linked to two PASS events (PURPLE support
`MULTIPLE`). Both are listed; `start_event_hc` is TRUE if either is
high confidence.

19 ends have no event: 16 with support `NONE` and 3 `TELOMERE`. A
`NONE` end is a copy number change PURPLE found from read depth with no
SV call. The SV table holds such points as FILTER `INFERRED` events
(8,241), which the SV report leaves out, so they are not in sheet
`records`.

Option: list INFERRED events as a fourth record kind. Not built; ask.

### 2.8 Breakends that are not on a segment boundary, and the reverse

Checked over all segments of `cnv.somatic.tsv`, outside the script:

- 22,000 of the 22,010 segment starts with SV support are within 1 base
  of a PASS breakend; 10 are more than 1 kb from any.
- 22,129 of the 22,361 PASS breakends are on a segment boundary; 232
  are not (40 of them on high-confidence events).

The 10 and the 232 are not explained yet. They do not touch this
report, where every SV-supported end is linked, but the Prism CNV
report will use all segments and needs the 1-base rule to hold or the
exceptions understood.

### 2.9 The report depends on two other reports being current

The script read `prism_sv_events.csv`, `prism_sv_report.xlsx` and
`orange_cnv_report.xlsx`. If one is rebuilt, this report must be
rebuilt. The script detects an events CSV and SV workbook that disagree
(its SV counts must equal sheet `genes`), but not a stale ORANGE CNV
report.

A fusion's two genes came from sheet `fusions_real` (later
`putative_fusions`) by fusion name. The events CSV has only the
names. If a name had two different gene pairs the script stopped. (That sheet was replaced on 2026-12-09 by
`fusion_events`, which has the genes on every row, one row per fusion
per tumor; a rebuilt combined report would read them there.)

### 2.10 Small variants are not in the altered count

Altered means SV or copy number. A gene with a point mutation or small
indel in a tumor is not altered here. `tumors_all_altered` is not a
count of tumors with any hit in the gene.

### 2.11 Same-gene fusions and at-breakend genes are not altered

Decided, listed here so the choice is visible:

- 96 LINX fusions of a gene with itself (101 events) are not fusions.
  Their genes still count as disrupted when LINX marks them so.
- A gene at or near a breakend, not disrupted and in no fusion, is not
  altered: 5,161 of the 12,563 rows of `gene_by_tumor`. LINX's
  at-breakend genes include genes with a transcript that starts up to
  10 kb past the breakend (`SV_REPORT.md`, section 5.3).
- LOH counts as altered (6 gene and tumor pairs, all in tumors without
  a normal), although the total copy number need not change.
