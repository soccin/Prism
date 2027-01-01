# How LINX defines a gene fusion

## Summary

A LINX fusion is a structural variant (SV) that joins two genes so that
a fused transcript is possible on the rearranged DNA. It is a
prediction from DNA, not an observed fusion: no RNA is used.

LINX calls a fusion when:

- the two ends of the SV (or of a short chain of SVs) lie in two genes:
  inside the 5' gene, and inside or up to 100 kb before the 3' gene;
- the 5' gene is transcribed toward the junction and the 3' gene away
  from it, so one transcript could run from the first gene into the
  second;
- the break in the 3' gene is before the end of its protein-coding
  sequence.

As run by oncoanalyser, LINX does not require the reading frame to be
kept, a partner known from other cancers, or any RNA evidence. Its
fusions therefore range from in-frame chimeric proteins, through
out-of-frame joins and promoter swaps (the whole 3' gene behind the 5'
gene's promoter), to genes placed next to an enhancer (immunoglobulin,
T-cell receptor or BCL11B). LINX records the frame for each fusion. It
"reports" a fusion only if a partner is on Hartwig's list of known
fusion genes and further rules pass.

The rest of this note gives the exact rules. They were checked in the
LINX source at tag `linx-v2.3.1` (the version in oncoanalyser 3.0.0);
recheck them after an upgrade. LINX writes its fusions to
`<sample>.linx.fusion.tsv`, one row per fusion.

## Conditions

1. **Genes at both ends.** Each end lies inside a gene or up to 100 kb
   before the gene's first base (250 kb near the target genes of known
   enhancer fusions).
2. **Orientation.** At one end the gene is transcribed toward the
   junction (the 5' partner); at the other end it is transcribed away
   from it (the 3' partner).
3. **5' partner.** The break is inside the transcript (exon or intron),
   not in front of it, and disrupts it. The transcript is
   protein-coding, nonsense-mediated decay, retained intron or
   processed transcript.
4. **3' partner.** The transcript has a coding region and more than one
   exon. The break is before the end of the coding region, and the join
   does not land in the last exon. A break in front of the gene joins
   its second exon, and no splice acceptor of another gene may lie in
   between.
5. **Allowed joins.** Coding sequence to coding sequence; or the 5'
   gene's untranslated start (or a non-coding isoform) to the 3' gene
   before its start codon. A 5' break after the stop codon is not
   rejected.
6. **Single breakends** (one side not placed) only if that side aligns
   to an enhancer region or to a known fusion gene.
7. **Chains.** An SV in a chain is tested only as part of the chain.
   The links total at most 150 kb, and the path may not pass a splice
   acceptor of another gene.
8. **One fusion per SV** (or pair of SVs): the best-scoring pair of
   genes and transcripts, not always the canonical transcripts.

Exceptions:

- **Known pairs.** For gene pairs on Hartwig's known-fusion list, the
  5' break need not disrupt the transcript (condition 3), coding to
  untranslated start and the reverse are allowed (condition 5), and
  the chain may pass another gene's splice acceptor (condition 7).
- **Enhancer fusions** (5' partner an immunoglobulin, T-cell receptor
  or BCL11B enhancer region, named `@IGH`, `@BCL11B` etc.): orientation
  and condition 4 are not checked. The 3' break is usually in front of
  the gene's coding start; for some genes (BCL2, MYC and others) it may
  be up to 500 kb past the gene.
- **Enhancer targets** (`reportedType` PROMISCUOUS_ENHANCER_TARGET: a 3'
  partner that the known fusion file defines by position, C19MC and the
  regions around TERT; `SpecialFusions.formEnhancerTargetFusion`): the
  5' partner is the first gene LINX attached to the other end, in its
  canonical transcript, and conditions 2 to 5 are not checked, so the 5'
  break can also be in front of the 5' gene. C19MC has no transcript.
  LINX always writes these fusions as OUT_OF_FRAME.

## Reading frame

LINX computes the frame at the junction and writes it in `phased`:

- `INFRAME`: the frame is kept;
- `SKIPPED_EXONS`: in frame only if one or more exons are skipped;
- `OUT_OF_FRAME`: not in frame.

The frame is not required unless LINX is run with
`-skip_unphased_fusions`. The setting is in the LINX log
(`fusion config: requirePhaseMatch(...)`); oncoanalyser 3.0.0 does not
set it.

`INFRAME` is also written when neither side joins coding sequence
(untranslated start to untranslated start, or an enhancer). So
`INFRAME` alone does not mean a chimeric protein. For that, both
breakends must have `codingType` = CODING in `breakend.tsv`.

## Reported fusions

`reported` is TRUE only when a gene pair or gene is on Hartwig's
known-fusion lists and further checks pass. `reportableReasons` says why
a fusion is not reported. Only reported fusions appear in the ORANGE
report.

Checked in `FusionReportability.determineReportability` unless another
method is named; limits are constants of `FusionConstants`.

**First check.** `reportedType` NONE or ENHANCER_PROMISCUOUS gives
`NOT_KNOWN`, and no other check is made.

**Further checks**, for the other types:

| Reason | The fusion is not reported if | Not applied, or wider, for |
|---|---|---|
| `UNPHASED_NOT_KNOWN` | `phased` is OUT_OF_FRAME | known pairs; exon to exon EXON_DEL_DUP |
| `UNPHASED_5P_UTR` | OUT_OF_FRAME, and the 5' break is after the coding start of a transcript with a coding region | exon to exon EXON_DEL_DUP |
| `UNPHASED_SHORT` | OUT_OF_FRAME, and the breaks are on one chromosome at most 1,000,000 bases apart (`SHORT_UNPHASED_DISTANCE_KNOWN`) | exon to exon EXON_DEL_DUP |
| `SGL_NOT_KNOWN` | an SV of the fusion is a single breakend | known pairs, enhancer known pairs |
| `PRE_GENE_DISTANCE` | a break is more than 10,000 bases in front of its transcript (`getMaxUpstreamDistance`, `BreakendTransData.getDistanceUpstream`; `MAX_UPSTREAM_DISTANCE_OTHER`) | known pairs 100,000; enhancer known pairs 250,000; high impact genes no limit on the 3' side |
| `NMD` | the 3' transcript's biotype is nonsense_mediated_decay | |
| `NEG_SPLICE_ACC_DISTANCE` | a splice acceptor of another gene lies between the 3' break and the 3' gene | enhancer fusions |
| `EXON_SKIPPING` | an exon is skipped on either side (`permittedExonSkipping`) | known pairs, enhancer fusions, EXON_DEL_DUP, high impact genes, known exon ranges |
| `CHAIN_TERMINATED` | another SV of the chain interrupts one of the transcripts | known pairs, enhancer known pairs, EXON_DEL_DUP (`allowSuspectChains`), high impact genes |
| `NON_DISRUPTIVE_CHAIN` | chained, and both breaks are in the same intron of the 5' transcript (`DisruptionFinder.isNonDisruptiveChainedPair`) | |
| `INVALID_TRAVERSAL` | the chain passes a splice acceptor of another gene | known pairs, enhancer known pairs, EXON_DEL_DUP |
| `CHAIN_LINKS` | more than 4 chain links (`FUSION_MAX_CHAIN_LINKS`) | |

- The 5' break of a gene fusion is never in front of its transcript
  (`FusionFinder.isValidUpstreamTranscript`), so `PRE_GENE_DISTANCE` is
  about the 3' break. Only an enhancer target can fail it on the 5' side.
- Fusions that fail `NEG_SPLICE_ACC_DISTANCE` or `INVALID_TRAVERSAL` are
  not in `fusion.tsv` (`FusionDisruptionAnalyser.persistFusion`), and
  neither are those that fail `NON_DISRUPTIVE_CHAIN`
  (`FusionDisruptionAnalyser.findChainedFusions`).
- High impact genes are marked in the known fusion file
  (`HighImpactPromiscuous`): as 3' partner ALK, BRAF, MET, NRG1, NTRK1,
  NTRK2, NTRK3, RET and ROS1, as 5' partner FGFR1, FGFR2 and FGFR3.

**Protein domains** (`PROTEIN_DOMAINS`;
`FusionFinder.findTopReportableFusion`,
`FusionReportability.validProteinDomains`). Made on a fusion that passed
the checks above, for known pairs and promiscuous genes: the 3' gene
must not lose a protein kinase, ETS, EGF-like, ankyrin repeat, basic
leucine zipper, HMG box or bromodomain, or keep a Raf-like Ras-binding
domain.

The Prism SV report makes the checks of the table that `fusion.tsv`
fusions can fail, with the limits for a fusion that is not a known pair,
for every gene (sheet `hc_fusions`; `SV_REPORT.md` section 7).

## Source

`FusionFinder` (`findFusions`, `isValidUpstreamTranscript`,
`isValidDownstreamTranscript`, `transcriptPairHasFusion`,
`checkEnhancerFusion`), `FusionDisruptionAnalyser`
(`findSingleSVFusions`, `findChainedFusions`, `extractUniqueFusions`,
`persistFusion`), `FusionReportability`, `FusionConstants`,
`SpecialFusions`, `GeneFusion`, `BreakendTransData`, `DisruptionFinder`,
`FusionConfig`, `BreakendGenePrep`; window sizes and downstream
distances from the known fusion file `known_fusion_data.38.csv`.
