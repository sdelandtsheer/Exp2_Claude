# Shared ERV-associated chromatin in human and mouse trophoblast

**Run disposition — TECHNICAL_FAILURE**

## Abstract

No interpretable biological comparison was completed.
The analysis distinguishes gene-neighborhood recurrence from independent regulatory recruitment. A proximity signal cannot establish enhancer function, the target gene or selection.

## Scientific background

Frost et al. identified 12 genes near selected active elements in both species. We ask how often this should occur given the marginal frequencies, then condition on local opportunities in a broader assay-matched analysis.

## Methods

The benchmark uses the published BioMart table, SeqMonk gene starts and selected-family intervals. We retain source multiplicities for reproduction, then discard stable-ID pairs with multiple joined rows. The distance rule is strictly below 50 kb. Other radii are sensitivity checks.
The planned expanded design uses hg38 and mm10 autosomal coding TSSs, distal ERV fragment midpoints and matched CUT&Tag peak sets. It fixes human and mouse positive totals within strata defined by ERV opportunities, nonrepeat chromatin and expression. It conditions on observed margins and convolves hypergeometric laws. Intervals invert equal-tailed tests under a common odds ratio. Power is conditional on the margins. These calculations assume exchangeability. Spatial dependence can invalidate the uncertainty estimates.

## Results

The benchmark did not pass. No dependent comparison is interpreted.

The genome-wide screen did not complete. Partial tables, if present, are diagnostic only.

The outgroup contrast is unresolved. No polarized gain is claimed.

## Discussion and limitations

Selected repeat families, annotation changes, promoter assignments, correlated neighborhoods and differential mappability can alter the overlap. Expression adjustment can also remove an effect of an active element. The two species represent a single evolutionary comparison. Non-detection cannot exclude locus-specific recruitment. Independent data, calibrated spatial controls and ancestry checks are required before drawing a general evolutionary conclusion.

## Execution record and recovery

Worker return 0. Worker returned normally. The following snapshots changed relative to the reference run — [].

- 2026-12-18T11:36:02.763159+00:00 · self_test · complete Boundary and conditional probability checks passed
- 2026-12-18T11:36:02.763251+00:00 · benchmark · started 
- 2026-12-18T11:36:02.772127+00:00 · benchmark · failed Uncached input in offline run
- hrna · failed · Uncached input in offline run
- mrna · not reached · See stage history.
- orth · not reached · See stage history.
- human · not reached · See stage history.
- mouse · not reached · See stage history.
- hH3K27ac · not reached · See stage history.
- hH3K4me1 · not reached · See stage history.
- hH3K4me3 · not reached · See stage history.
- hrmsk · not reached · See stage history.
- hsizes · not reached · See stage history.
- mH3K27ac · not reached · See stage history.
- mH3K4me1 · not reached · See stage history.
- mH3K4me3 · not reached · See stage history.
- mrmsk · not reached · See stage history.
- msizes · not reached · See stage history.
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
