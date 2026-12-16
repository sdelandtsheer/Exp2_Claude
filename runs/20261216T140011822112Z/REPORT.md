# Shared ERV-associated chromatin in human and mouse trophoblast

**Run disposition — BENCHMARK_ONLY**

## Abstract

The selected-family benchmark was reproduced. The expanded hypothesis remains untested.
The analysis distinguishes gene-neighborhood recurrence from independent regulatory recruitment. A proximity signal cannot establish enhancer function, the target gene or selection.

## Scientific background

Frost et al. identified 12 genes near selected active elements in both species. We ask how often this should occur given the marginal frequencies, then condition on local opportunities in a broader assay-matched analysis.

## Methods

The benchmark uses the published BioMart table, SeqMonk gene starts and selected-family intervals. We retain source multiplicities for reproduction, then discard stable-ID pairs with multiple joined rows. The distance rule is strictly below 50 kb. Other radii are sensitivity checks.
The planned expanded design uses hg38 and mm10 autosomal coding TSSs, distal ERV fragment midpoints and matched CUT&Tag peak sets. It fixes human and mouse positive totals within strata defined by ERV opportunities, nonrepeat chromatin and expression. It conditions on observed margins and convolves hypergeometric laws. Intervals invert equal-tailed tests under a common odds ratio. Power is conditional on the margins. These calculations assume exchangeability. Spatial dependence can invalidate the uncertainty estimates.

## Results

The published comparison yielded 12 shared rows. After excluding 53 ambiguous joined rows, 15,288 pairs remained. At 50 kb we observed 12 against 14.969 expected under naive independence. The upper-tail probability was 0.8220. This is a descriptive benchmark.

| Comparison | Pairs | H | M | Both | Expected | OR | 95% limits | Two-sided p | Power at OR 2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Published rows | 15341 | 658 | 351 | 12 | 15.055 | 0.786 | 0.4 to 1.401 | 0.5094 | 0.8316 |
| 10000 bp | 15288 | 162 | 65 | 1 | 0.689 | 1.462 | 0.03622 to 8.557 | 1 | 0.04647 |
| 25000 bp | 15288 | 341 | 157 | 4 | 3.502 | 1.148 | 0.307 to 3.026 | 0.9311 | 0.3683 |
| 50000 bp | 15288 | 652 | 351 | 12 | 14.969 | 0.7908 | 0.4024 to 1.41 | 0.5238 | 0.8238 |
| 100000 bp | 15288 | 1251 | 713 | 52 | 58.344 | 0.8776 | 0.6446 to 1.173 | 0.4168 | 0.9998 |

![Selected-family distance sensitivity](benchmark.svg)

The genome-wide screen did not complete. Partial tables, if present, are diagnostic only.

The outgroup contrast is unresolved. No polarized gain is claimed.

## Discussion and limitations

Selected repeat families, annotation changes, promoter assignments, correlated neighborhoods and differential mappability can alter the overlap. Expression adjustment can also remove an effect of an active element. The two species represent a single evolutionary comparison. Non-detection cannot exclude locus-specific recruitment. Independent data, calibrated spatial controls and ancestry checks are required before drawing a general evolutionary conclusion.

## Execution record and recovery

Worker return 0. Worker returned normally. The following snapshots changed relative to the reference run — [].

- 2026-12-16T14:00:11.885706+00:00 · self_test · complete Boundary and conditional probability checks passed
- 2026-12-16T14:00:11.885787+00:00 · benchmark · started 
- 2026-12-16T14:00:15.754502+00:00 · benchmark · complete 
- 2026-12-16T14:00:15.754588+00:00 · annotation_h · started 
- 2026-12-16T14:00:22.541433+00:00 · annotation_h · failed hsizes unavailable after retries
- 2026-12-16T14:00:22.541492+00:00 · annotation_m · started 
- 2026-12-16T14:00:29.324608+00:00 · annotation_m · failed msizes unavailable after retries
- 2026-12-16T14:00:29.324830+00:00 · genome · unavailable One or both annotation sets missing
- hH3K27ac · not reached · See stage history.
- hH3K4me1 · not reached · See stage history.
- hH3K4me3 · not reached · See stage history.
- hrmsk · not reached · See stage history.
- hsizes · failed · hsizes unavailable after retries
- mH3K27ac · not reached · See stage history.
- mH3K4me1 · not reached · See stage history.
- mH3K4me3 · not reached · See stage history.
- mrmsk · not reached · See stage history.
- msizes · failed · msizes unavailable after retries
- hgtf · not reached · See stage history.
- mgtf · not reached · See stage history.
- hchain · not reached · See stage history.
- mchain · not reached · See stage history.
- h_external · not reached · See stage history.
- chain9 · not reached · See stage history.
- m_external · not reached · See stage history.

Re-run the same source with unavailable public inputs restored. Keep first-run checksums intact. No missing biological value was set to zero.

## Data, code and attribution

See sources.json for retrieval attempts and hashes, integrity.tsv for run files and the supplied program for the exact transformations. This run uses public processed records. Source terms apply. Authorship, competing interests and funding have not been inferred.

- [Frost et al. 2023](https://doi.org/10.1038/s41594-023-00960-6)
- [Source repository](https://github.com/MBrancoLab/Frost_2022_hTroph)
- [GSE200761](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200761)
- [Additional human ChIP data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208361)
- [Additional mouse ChIP data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42207)
- [Chuong et al. 2013](https://doi.org/10.1038/ng.2553)
- [Primate and rodent placentae](https://doi.org/10.1093/molbev/msab223)
- [Regulatory transposable elements in ENCODE](https://doi.org/10.1038/s41467-024-51921-6)
