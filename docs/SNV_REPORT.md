# Small variant reports

This document covers the somatic small variant results (SNVs, MNVs and
indels) Prism makes after oncoanalyser: the ORANGE SNV report,
`scripts/orangeSnvReport.R`, which collects ORANGE's small variant
records of every sample and checks them against the PURPLE files
(section 2), and the Prism SNV report, `scripts/prismSnvReport.R`,
which lists every protein-changing somatic variant and marks PURPLE's
drivers with a column instead of keeping only them (section 3).

Neither report holds germline variants (user decision of 2026-12-07:
germline reporting needs IRB approval). The Prism SNV report holds no
values of the normal sample; the ORANGE SNV report keeps ORANGE's
`genotypeStatus` (the normal's genotype at the variant) as ORANGE
wrote it (section 2.1).
The germline VCF and ORANGE's `germlineVariants` and
`germlineDrivers` are not read.

Every statement about a Hartwig tool below was checked in its source
code at the tag the run used (PURPLE `purple-v4.4`, ORANGE
`orange-v5.0.1`, hmftools repository) and against this run's files.
Numbers are from the second pipeline run of the cohort (reports of
2026-12-07; 14 tumors, 8 with a matched normal).

Contents:

1. How PURPLE selects driver variants
2. The ORANGE SNV report (`scripts/orangeSnvReport.R`)
3. The Prism SNV report (`scripts/prismSnvReport.R`)

## 1. How PURPLE selects driver variants

PURPLE's somatic VCF (`out/<group>/purple/<tumor>.purple.somatic.vcf.gz`)
holds SAGE's calls with PAVE's annotation (INFO `IMPACT`: gene,
canonical transcript, effects, canonical coding effect, splice region,
HGVS, other reportable effects, worst coding effect) and PURPLE's
values (copy number, purity-adjusted VAF, biallelic). With a matched
normal it holds SAGE's PASS records only (PAVE drops the rest); those
PAVE labels `PON` or `PONGnomad` keep that label in FILTER
(`ACTUAL_METHODS.md` section 1). Without one it holds only the PASS
records. PASS records per tumor in this run: 6,776 to 162,851.

PURPLE 4.4 (`SomaticStream`, `SomaticVariantDrivers`,
`ReportablePredicate`) sets the INFO flag `REPORTED` on a PASS record:

- of a gene of the driver gene panel whose entry reports somatic
  variants (`reportMissense`, `reportNonsense`, `reportSplice` or
  `reportSomaticHotspot` TRUE),
- that is a candidate: a hotspot (INFO `HOTSPOT`), a protein-changing
  canonical coding effect (MISSENSE, NONSENSE_OR_FRAMESHIFT, SPLICE) or
  in a canonical splice region,
- and is reportable: a hotspot with `reportSomaticHotspot` TRUE, or any
  effect on the canonical transcript, or on a transcript the panel adds
  (`additionalReportedTranscripts`), of a type the panel reports:
  missense, inframe and phased missense or inframe (`reportMissense`);
  frameshift, stop gained, stop lost, start lost (`reportNonsense`);
  splice donor or acceptor (`reportSplice`).

A second rule (`checkPhasedReportableVariants`): from each REPORTED
record with a phased missense or phased inframe effect, PURPLE walks
back and forward over the PASS records with a protein-changing
canonical effect, skips REPORTED ones, and sets REPORTED on each that
shares a local phase set (INFO `LPS`) id, stopping at the first that
does not. It added no variant in this run.

PURPLE's somatic driver catalog (`driver.catalog.somatic.tsv`) gets a
MUTATION row per tumor, panel gene with candidates and `cnv.gene.tsv`
transcript of the gene (the gene's only transcript if it has one in
`cnv.gene.tsv`; else those a variant has a coding effect on)
(`SomaticVariantDriverFinder`). The row is REPORTED if a variant of
the gene is a hotspot or has a coding effect on that transcript, and
a variant of the gene is reportable. Its likelihood method, in this order (`OncoDrivers`,
`TsgDrivers`):

| Method | When | Likelihood |
|---|---|---|
| SPLICE_REGION | no variant is a hotspot or has a coding effect on the transcript | 0 |
| HOTSPOT | a variant is a hotspot | 1 |
| BIALLELIC | TSG gene: a variant that changes the protein on the canonical or another reportable transcript, other than a missense SNV or MNV, is biallelic | 1 |
| INFRAME | ONCO gene: an inframe indel with repeat count (`REP_C`) 7 or less | 1 |
| DNDS | otherwise | from Hartwig's dNdS model and the tumor's variant counts |

Its counts (missense, nonsense, splice, inframe, frameshift) classify
each variant by type and canonical coding effect (`DriverImpact`): an
indel with NONSENSE_OR_FRAMESHIFT is a frameshift, an indel with
MISSENSE an inframe.

Panel genes whose four somatic flags are all FALSE (in the panel for
copy number, SVs or germline) get no REPORTED variant and no MUTATION
row.

## 2. The ORANGE SNV report (`scripts/orangeSnvReport.R`)

### 2.1 What ORANGE lists

ORANGE 5.0.1 (`PurpleDataLoader`, `PurpleInterpreter`,
`PurpleVariantFactory`):

- `purple.somaticVariants`: the somatic VCF records with FILTER PASS
  and the REPORTED flag, on chr1 to chr22, chrX and chrY, with a tumor
  read count above 0.
- `purple.somaticDrivers`: the somatic driver catalog rows that are not
  NOT_REPORTED. The report lists the MUTATION rows; the copy number
  rows are in `orange_cnv_report.xlsx`.

Rules ORANGE uses for the fields, as the report recomputes them:

- `type`: SNP, MNP or INDEL from the REF and ALT lengths.
- `canonicalImpact`: from `IMPACT`; `affectedExon` and `affectedCodon`
  from INFO `PAVE_TI` of the canonical transcript, 0 if none. PAVE
  effect names are mapped to ORANGE's (`missense_variant` to MISSENSE,
  unknown names to OTHER). `PurpleTranscriptImpact.effects` is a
  `Set<PurpleVariantEffect>`, so the JSON lists each effect once, in
  the order the `PurpleVariantEffect` enum declares, not in PAVE's
  order: PAVE `frameshift_variant&stop_gained` is
  `["STOP_GAINED", "FRAMESHIFT"]`, and two unknown names give OTHER
  once. The check compares in that order (orange-datamodel at
  `orange-v5.0.1`; the order seen in a run's JSON; the generated
  Immutables builder that stores the set was not read).
- `otherImpacts`: the other reportable effects whose transcript is in
  INFO `REPORTABLE_TRANSCRIPTS`, effects as in `canonicalImpact`.
  ORANGE copies codon, exon, splice region and coding effect into them
  from the canonical impact.
- `tumorDepth`: total = the larger of FORMAT DP and the sum of AD;
  allele = the AD of ALT.
- `adjustedCopyNumber`, `adjustedVAF`, `minorAlleleCopyNumber`,
  `variantCopyNumber`: INFO `PURPLE_CN`, `PURPLE_AF`, `PURPLE_MACN`,
  `PURPLE_VCN`; 0 if absent.
- `biallelic`: the INFO flag `BIALLELIC`; `biallelicProbability`: INFO
  `BIALLELIC_PROB`, else 1 if `biallelic` and 0 if not.
- `hotspot`: HOTSPOT or NEAR_HOTSPOT from the INFO flags of those
  names, else NON_HOTSPOT.
- `repeatCount`: INFO `REP_C`; `subclonalLikelihood`: INFO `SUBCL`;
  0 if absent.
- `reported` and `canonicalImpact.reported`: TRUE; `rnaDepth`: null.
- `driverLikelihood`: of the first MUTATION catalog row of the gene
  that is not NOT_REPORTED, else 0. It is per gene, not per variant.
- `genotypeStatus`: from the normal's GT (HOM_REF, HET, HOM_ALT);
  UNKNOWN without a normal. ORANGE writes it; the report keeps it as
  written.
- `somaticLikelihood`: INFO `SOM_LH`, written by PURPLE in tumor-only
  runs; UNKNOWN otherwise.
- `localPhaseSets`: the `LPS` ids a variant shares with another variant
  of ORANGE's own list within 1,000 bases; null if none.
- `clinvarPathogenicity`, `gnomadFrequency`: null for somatic records.
- `plotFilename`: a SAGE plot of the variant in
  `out/<group>/sage/visualiser/` (file name with
  `.sage.<gene>_<chromosome>_<position>_<ref>_<alt>`); the check
  accepts any of the variant's plots, and null only if it has none.
- `driverInterpretation` (`somaticDrivers`): HIGH at a likelihood of
  0.8 or more, MEDIUM at 0.2 or more, else LOW
  (`DriverInterpretation.interpret`).

### 2.2 Running it

```
Rscript --vanilla Prism/scripts/orangeSnvReport.R [OUT_DIR] [DB_DIR] [SNV_DIR]
```

Run from the project folder, as a job (it reads every somatic VCF).
`OUT_DIR` defaults to `out`, `DB_DIR` to `res/prism/db`, `SNV_DIR` to
`res/prism/snv`. It reads `DB_DIR/samples.tsv`, the ORANGE JSON of
every tumor, the PURPLE files `somatic.vcf.gz`,
`driver.catalog.somatic.tsv` and `purity.tsv`, the SAGE plot names,
and the driver gene panel PURPLE used (from
`out/logs/<group>/purple.<group>.command.{sh,run}`). It writes
`SNV_DIR/orange_snv_report.xlsx`.

### 2.3 The workbook

Column widths: `prism_methods.md` section 8.

| Sheet | One row is | Rows (this run) |
|---|---|---|
| `somatic_variants` | an ORANGE `somaticVariants` record, fields as written, plus `catalog_*` (the catalog row of `driverLikelihood`) and `vcf_*` (TIER, QUAL, tumor AF, MAPPABILITY, GND_FREQ, PON_COUNT, CLNSIG, LPS, KT) | 107 |
| `mutation_drivers` | an ORANGE `somaticDrivers` record of type MUTATION, plus the catalog's chromosome, band, counts, biallelic, copy numbers, and `somatic_variants` (the number of rows of the gene and tumor on sheet `somatic_variants`) | 101 |
| `driver_gene_panel` | a gene of the panel, as written | 514 |
| `samples` | a tumor: purity, ploidy, ORANGE's TMB, TML and MSI values, counts | 14 |
| `about`, `glossary` | a rule or term; a column | |

### 2.4 Checks

The run stops, naming the field, if the JSON's `somaticVariants` are
not exactly the PASS REPORTED records of the VCF, its `somaticDrivers`
not exactly the catalog rows that are not NOT_REPORTED, or any field
of any record differs from the value recomputed by the rules of 2.1
(every field of `PurpleVariant` and `PurpleDriver`), or if a record
has fields other than ORANGE 5.0.1's. It also stops on a REPORTED
record that is not PASS, has two ALT alleles or lacks a 10-field
`IMPACT`; on records outside chr1 to chr22, chrX, chrY; and on a gene
not in the panel. ORANGE's TMB, TML and MSI values are checked against
`purity.tsv`. A record must have exactly ORANGE 5.0.1's fields, none
missing and none extra. It also stops if an input file, the JSON or
the panel is missing or ambiguous (task scripts, staging links,
groups that differ, a gene listed twice), `purity.tsv` is not one row
per tumor, the VCF lacks the tumor or normal column, a REPORTED
record has INFO `NT`, appears twice, or has no tumor read counts
(ORANGE would drop it; the report stops instead), a JSON `sampleId`
differs, `somaticVariants` or `somaticDrivers` are empty in every
tumor, or a column has no glossary entry or an entry matches no
column. This run: all 107 variants and 101 drivers equal.

## 3. The Prism SNV report (`scripts/prismSnvReport.R`)

### 3.1 What differs from ORANGE

| | ORANGE SNV report | Prism SNV report |
|---|---|---|
| Genes | panel genes that report somatic variants | every gene whose canonical transcript is protein_coding |
| Variants | REPORTED (107) | PASS and protein-changing (2,721) |
| Drivers | the rows | column `driver` (REPORTED); `in_driver_panel`, `driver_likelihood` |
| Tumor-only tumors | kept | kept; `has_normal`, `somatic_likelihood` |
| Normal sample values | `genotypeStatus` as ORANGE writes it | none |
| Germline | none | none |

### 3.2 The rule

User decisions of 2026-12-07:

- **Rows**: the PASS records of PURPLE's somatic VCF whose canonical
  coding effect (`IMPACT` CanonicalCodingEffect) is MISSENSE (missense
  and inframe), NONSENSE_OR_FRAMESHIFT (nonsense, frameshift, start or
  stop lost) or SPLICE (splice donor or acceptor), in a gene whose
  canonical transcript has Ensembl biotype protein_coding. A variant
  that changes the protein only on another transcript is not a row.
  The biotype is that of the `IMPACT` transcript in the Ensembl data
  cache PAVE used (`-ensembl_data_dir` in
  `out/logs/<group>/pave_somatic.<group>.command.*`,
  `ensembl_trans_exon_data.csv`); the run checks that it is the
  canonical transcript of the gene there, with the same gene name and
  chromosome. The same rule as in the SV
  and CNV reports; it leaves out genes Ensembl labels
  protein_coding_LoF (10 variants in this run).
- **`driver`**: the REPORTED flag, so ORANGE's 107 variants are the
  rows with `driver` TRUE. All REPORTED variants of this run are rows.
- **`driver_likelihood`**, **`driver_likelihood_method`**: from the
  catalog MUTATION row of the gene's canonical transcript in the
  tumor, REPORTED or not; empty for genes without a row.
- **`variant_class`**: PURPLE's `DriverImpact` (MISSENSE, NONSENSE,
  FRAMESHIFT, INFRAME, SPLICE).
- **Tumor-only tumors** are kept. `somatic_likelihood` (PURPLE's
  `SOM_LH`, HIGH, MEDIUM, LOW) is written for them only;
  `gnomad_freq` and `pon_count` help judge them. No variant is removed.

### 3.3 Running it

```
Rscript --vanilla Prism/scripts/prismSnvReport.R [OUT_DIR] [DB_DIR] [SNV_DIR]
```

As a job, with the same defaults as 2.2. It reads `DB_DIR/samples.tsv`;
of every tumor `somatic.vcf.gz`, `driver.catalog.somatic.tsv`,
`cnv.gene.tsv` (for the check) and `purity.tsv`; the driver gene
panel PURPLE used (the run checks PAVE used the same) and the Ensembl
data cache PAVE used. It writes `SNV_DIR/prism_snv_report.xlsx` and
`SNV_DIR/prism_snv_events.csv` (sheet `events_hc`). Both SNV reports
together on this run: 42 seconds, 1.3 GB (job script outside Prism,
`/scratch/core001/bic/socci/prismsnv01/snvReports.sh`).

### 3.4 The workbook

Column widths: `prism_methods.md` section 8.

| Sheet | One row is | Rows (this run) |
|---|---|---|
| `genes` | a gene with a row in `events_hc`, by `total_count`, high to low, then genome order | 2,322 |
| `events_hc` | a protein-changing PASS variant of a protein-coding gene in a tumor | 2,721 |
| `samples` | a tumor: purity, ploidy, TMB, TML, MSI (`purity.tsv`), counts | 14 |
| `about` | a rule or term, with its definition and count | 10 |
| `glossary` | a column, the sheets that have it, what it holds | |

- `events_hc` has the variant (`chromosome`, `position`, `ref`, `alt`;
  `band` as `1p36.33`; `variant_type` SNP, MNP or INDEL;
  `variant_class`, PURPLE's `DriverImpact`), the driver columns,
  `in_driver_panel` (the gene is in the panel PURPLE used), PAVE's
  annotation of the canonical transcript (`coding_effect`, `effects`,
  `hgvs_coding`, `hgvs_protein`, `transcript`, `splice_region`,
  `other_reportable_effects`), `hotspot`, `clinvar`, the tumor's read
  counts and VAF, PURPLE's values (purity-adjusted VAF, copy numbers,
  biallelic, subclonal and somatic likelihood, and `kataegis`), SAGE's
  (`tier`, `qual`, `local_phase_set`, `repeat_count`), PAVE's
  `mappability`, and `gnomad_freq` and `pon_count`, which SAGE writes
  for tumors with a matched normal and PAVE for tumor-only tumors
  (section 3.4.1). It keeps a `chromosome` column, unlike
  the CNV `events_hc`, because a variant is named by chromosome and
  position.
- `genes`: `band` and `in_driver_panel` as in `events_hc`;
  `total_count` is the number of distinct tumors with a row
  of the gene; `driver_count` of these with a driver row;
  `missense_count` to `splice_count` the tumors with a row of that
  class (a tumor with two classes counts in both); `variant_count` the
  rows; `with_normal` is `n/m`. `gene_start` and `gene_end` are the
  Ensembl gene's. No tumor-count cutoff.

#### 3.4.1 Which tool writes each annotation

Checked in the source at `sage-v5.0.2`, `pave-v1.9` and `purple-v4.4`
and in the run's VCFs (all 14 tumors):

- `gnomad_freq` (INFO `GND_FREQ`) and `pon_count` (`PON_COUNT`):
  SAGE runs with `-run_tinc`, `-pon_file` and `-gnomad_freq_dir`. In
  a tumor with a matched normal its TINC step
  (`TincVcfWriter.writeVcf`) writes both fields and their header
  lines. PAVE (`ReferenceData`) loads its own PON and gnomAD files
  only when the input header lacks these lines; otherwise it copies
  SAGE's values (`GnomadAnnotation.annotateFromContext`,
  `PonAnnotation.annotateFromContext`), and `VcfWriter.buildVariant`
  does not overwrite them. In this run the SAGE VCFs of the 8 tumors
  with a matched normal declare both fields, so their values are
  SAGE's; those of the 6 tumor-only tumors do not, so PAVE looks them
  up. SAGE and PAVE use the same files (`hmf_wgs_sage_pon_1000.38`,
  the `gnomad` folder). PAVE applies its `PON` and `PONGnomad` filters
  to the values either way (`ChromosomeTask.applyFilters`).
- `mappability` (`MAPPABILITY`): PAVE (`MappabilityChrCache`), from
  `mappability_150.38.bed.gz`; not in the SAGE VCFs.
- `kataegis` (`KT`): PURPLE (`KataegisQueue`, `KataegisEnrichment`);
  declared only in the PURPLE VCF.
- `tier` (`TIER`), `local_phase_set` (`LPS`), `repeat_count`
  (`REP_C`) and `qual` (the VCF QUAL column): SAGE; in the SAGE VCFs.

### 3.5 Checks

The run stops, naming the problem, if:

- a PURPLE file, the panel or the Ensembl data folder is missing, the
  groups used different ones, or PAVE and PURPLE used different panels;
- a somatic VCF has records outside chr1 to chr22, chrX, chrY, FILTER
  `.`, REPORTED on a record that is not PASS, a PASS record with two
  ALT alleles, or a PASS record with an `IMPACT` of other than 10
  fields (records without `IMPACT` are accepted);
- **the REPORTED flag of any PASS record differs from the rule of
  section 1**, recomputed for every PASS record of every tumor
  (including the phased rule);
- **the catalog MUTATION rows differ from the rows the rules of
  section 1 make** (tumor, gene, transcript; none missing on either
  side), or in reportedStatus, likelihood method, the five counts,
  biallelic, isCanonical, category, or a likelihood the method fixes
  (0 or 1; a DNDS likelihood must be between 0 and 1). This run: 115
  rows, all equal;
- an `IMPACT` transcript is not the canonical transcript of its gene in
  the Ensembl data, or the transcript's Ensembl gene name or
  chromosome differs from the record's; a gene name has two positions,
  a variant is listed twice in a tumor, or a count of `genes` differs
  from a recount of `events_hc`;
- an input is malformed: task scripts or staging links missing,
  `purity.tsv` not one row per tumor, `cnv.gene.tsv` `isCanonical` not
  true or false, the `IMPACT` splice region not true, false or empty,
  a somatic panel flag (`reportMissense`, `reportNonsense`,
  `reportSplice`, `reportSomaticHotspot`; the other flags are not
  read) not TRUE or FALSE or `likelihoodType` not ONCO or TSG, a panel
  gene, Ensembl gene ID, transcript name or catalog MUTATION row listed
  twice, or no tumor column in the VCF;
- a phased record would join a second driver category, a row has no
  variant class, `events_hc` has more rows than an Excel sheet holds,
  a gene of `events_hc` has no position, or a band is not of the form
  `1p36.33`;
- a column has no glossary entry, an entry matches no column, or a
  column is described twice.

Tested on 2026-12-07 by running both scripts on 10 changed copies of
the inputs of 3 tumors (links to the run's files with one file
changed): REPORTED removed from a driver (both scripts), REPORTED
added to a variant of a gene outside the panel, HOTSPOT added to a
driver, a catalog likelihood method changed, a catalog row removed, a
catalog missense count changed, a panel gene's `reportMissense` set
to FALSE, an `IMPACT` transcript replaced by an unknown one; for the
ORANGE report, a protein change edited in the JSON and a variant copy
number edited in the VCF. Each run stopped at the check meant for it,
naming the variant; an unchanged copy ran through. The phased rule
had no case in this run, so that part of the check has not been
exercised.

Checked against the files by a separate script (not in Prism; it
reads the VCFs with bcftools, finds the biotype by gene name instead
of by transcript, and takes the drivers from the ORANGE JSON): the
same 2,721 rows, none missing on either side, every value of every
column of `events_hc` equal (numbers within bcftools' 32-bit float
precision), `driver` TRUE on exactly ORANGE's 107 variants, every
count of `genes` and `samples` equal, and the workbook and the CSV
equal.

### 3.6 Results of this run

2026-12-07, second pipeline run of the cohort (14 tumors, 8 with a
matched normal):

- `events_hc`: 2,721 rows, 28 to 949 per tumor; MISSENSE 2,382,
  NONSENSE 119, FRAMESHIFT 95, INFRAME 46, SPLICE 79; SNP 2,553, MNP
  20, INDEL 148. 2,247 rows are from the 6 tumors without a matched
  normal, 1,580 of them from the 3 cell lines; `somatic_likelihood`
  of those: HIGH 837, MEDIUM 415, LOW 995.
- Left out as not protein_coding: 34 protein-changing variants
  (protein_coding_LoF 10, lncRNA 9, pseudogenes 9, IG_V and TR_V gene
  segments 4, nonsense_mediated_decay 2).
- `driver` TRUE: 107 rows, 1 to 30 per tumor, in 78 genes; likelihood
  method DNDS 92, BIALLELIC 9, HOTSPOT 6 (of the 101 ORANGE drivers:
  HIGH 23, MEDIUM 27, LOW 51). 36 rows of panel genes are not drivers.
  Hotspots: 6 rows (1 near a hotspot).
- `genes`: 2,322 genes; `total_count` 2 or more: 254; 3 or more: 34;
  highest 6 (TTN). Genes with a driver in more than one tumor: STAT3
  (4 tumors), PRDM1 and TP53 (3), and 16 genes with 2 (JAK1, BARD1,
  MBD4, PTPN13, FAT4, FAT1, APC, HLA-A, NBN, KLF4, SMC3, KMT2D,
  BRCA2, NPAP1, SUZ12, BCOR).

### 3.7 Reading it

- 2,614 of the 2,721 rows are not drivers. Long genes (TTN, MUC16,
  RYR2, USH2A) have more positions to mutate, so a high `total_count`
  is not by itself a sign of selection.
- Without a matched normal, germline variants are not removed by the
  normal's reads, so the rows of the tumor-only tumors can include
  germline variants. Use `somatic_likelihood`, `gnomad_freq` and
  `pon_count`; no row is removed (user decision).
- `driver_likelihood` is per gene and tumor: every variant of the gene
  in the tumor has the same value.
- `purity_adjusted_vaf` can be above 1, and on a few rows it is in the
  tens to thousands. It is PURPLE's value (INFO `PURPLE_AF`) as
  written; the report does not change or cap it. What it is and why
  it gets large:
  - PURPLE 4.4 (`PurityAdjuster.purityAdjustedVAF`, called from
    `SomaticPurityEnrichment`) computes

        purity_adjusted_vaf = VAF x (p x CN + N x (1 - p)) / (p x max(CN, 0.001))

    where VAF is the tumor's observed allele frequency
    (`tumor_alt_reads / tumor_depth`), p the tumor's purity (sheet
    `samples`), CN PURPLE's tumor copy number at the variant
    (`copy_number`) and N the normal copy number of the chromosome
    (about 2 on autosomes). On this run the formula with N = 2
    reproduces 2,628 of the 2,636 autosomal rows within 5% and 2,635
    within 10%.
  - It estimates the fraction of the tumor's copies at that position
    that carry the variant: the observed VAF with the normal cells'
    reads taken out. The expected range is 0 to 1 (1 = every tumor
    copy carries the variant). PURPLE does not cap it.
  - Above 1 means the reads show more of the variant than tumor cells
    alone can explain at that purity and copy number. The read signal
    is divided by the purity, so at low purity small differences in
    VAF or copy number grow. Example: a variant on one of two copies
    in every cell of the sample, normal cells included (as a germline
    heterozygous variant is), has VAF 0.5; at purity 0.18 and copy
    number 2 that gives 0.5 x 2 / 0.36 = 2.8.
  - Values in the tens to thousands come from a copy number near or
    below 0: the formula divides by max(CN, 0.001). PURPLE's
    `copy_number` is a fitted value and can be slightly below 0;
    there `variant_copy_number` is set to 0 by PURPLE
    (`max(0, purity_adjusted_vaf x CN)`).
  - This run: 709 rows above 1, 697 of them in the 6 tumors without a
    matched normal; 248 above 1.5; 20 above 10. 12 rows have
    `copy_number` at or below 0, all 12 above 10; the other 8 above 10
    have `copy_number` between 0.05 and 0.18. The two tumors with the
    lowest purity (0.18 and 0.19, both without a matched normal) have
    median values of 1.44 and 1.30; the tumors with a matched normal
    have 12 rows above 1 in total.
  - The `about` sheet repeats this with the counts of the run.
