# Shared ERV-associated chromatin in human and mouse trophoblast

**Run disposition — PROVISIONAL_EXCESS**

## Abstract

The conditional screen suggests excess co-occurrence of chromatin-marked ERV neighborhoods.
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

### Opportunity-conditioned screen

| Comparison | Pairs | H | M | Both | Expected | OR | 95% limits | Two-sided p | Power at OR 2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| main | 9678 | 664 | 1966 | 254 | 216.670 | 1.616 | 1.289 to 2.022 | 2.622e-05 | 1 |
| window25 | 8350 | 390 | 1383 | 128 | 94.700 | 2.008 | 1.509 to 2.662 | 1.467e-06 | 0.9968 |
| window100 | 10000 | 889 | 2367 | 377 | 337.662 | 1.49 | 1.219 to 1.82 | 8.621e-05 | 1 |
| no expression conditioning | 9678 | 664 | 1966 | 254 | 210.238 | 1.746 | 1.396 to 2.181 | 8.469e-07 | 1 |
| ac without me1 requirement | 9678 | 727 | 2176 | 297 | 255.721 | 1.573 | 1.277 to 1.935 | 1.712e-05 | 1 |
| published families harmonized | 64 | 4 | 30 | 2 | 1.333 | NA | 0.05128 to unbounded | 0.6667 | 0 |
| nonoverlap | 5843 | 417 | 1216 | 168 | 142.977 | 1.647 | 1.24 to 2.183 | 0.000494 | 0.9979 |
| without ZFP42 | 9677 | 663 | 1965 | 253 | 215.992 | 1.61 | 1.285 to 2.016 | 3.038e-05 | 1 |

![Adjusted sensitivity](screen.svg)

### Spatial sensitivity

Excess per 1,000 pairs was 3.857. h deletion range 1.20 to 6.52. m deletion range 1.85 to 5.86. These approximate jackknife intervals delete human (h) or mouse (m) chromosomes separately. They do not account for all forms of dependence. See leave_repeat.tsv for family influence.

### Separate H3K27ac ChIP peak sets

| Comparison | Pairs | H | M | Both | Expected | OR | 95% limits | Two-sided p | Power at OR 2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ChIP H3K27ac | 9669 | 1448 | 2314 | 487 | 439.814 | 1.273 | 1.105 to 1.466 | 0.0007926 | 1 |
| ChIP nonoverlap | 5839 | 869 | 1424 | 302 | 273.569 | 1.27 | 1.058 to 1.523 | 0.01005 | 1 |

GSE208361 human and GSE42207 mouse peaks were mapped to the same opportunity frame. Mouse points without a unique mm9 position were removed. The ChIP readout uses acetylation alone and reuses the discovery covariates. It tests assay robustness, with no claim of independent evolutionary replication.

### Exploratory specificity check

| Comparison | Pairs | H | M | Both | Expected | OR | 95% limits | Two-sided p | Power at OR 2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Matched ERV | 9176 | 612 | 1824 | 239 | 201.473 | 1.693 | 1.337 to 2.141 | 1.005e-05 | 0.9999 |
| Nearby nonrepeat | 9176 | 576 | 1854 | 226 | 204.236 | 1.418 | 1.099 to 1.826 | 0.006788 | 0.9997 |
| Double discordant | 20 | 12 | 10 | 8 | 7.167 | NA | 0.1341 to unbounded | 0.6667 | 0 |

For each ERV midpoint we sought an unused nonrepeat point 2–5 kb away assigned to the same gene. We restricted both arms to successful matches. The final row conditions on genes with activity in exactly one of the two sets in each species. Agreement in this row asks whether the two species favor ERV sites over local controls in the same genes. This contrast loses power and does not directly test the difference between the two odds ratios.

### Direct paired contrast

Subtracting the nonrepeat observed-minus-expected overlap from its ERV counterpart gave 1.718 extra shared positives per 1,000 matched pairs. h deletion range -0.54 to 3.97. m deletion range -0.46 to 3.89. These are approximate chromosome jackknife intervals with unequal group sizes. These checks do not establish ERV-specific excess.

### Outgroup alignment sensitivity

| Comparison | Pairs | H | M | Both | Expected | OR | 95% limits | Two-sided p | Power at OR 2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Shorter aligned flank span | 158 | 7 | 12 | 0 | 0.462 | 0 | 0 to 14.56 | 1 | 0.01148 |

A short span is consistent with an insertion or a deletion in the comparison lineage. Independent origins need stronger evidence.

## Discussion and limitations

Selected repeat families, annotation changes, promoter assignments, correlated neighborhoods and differential mappability can alter the overlap. Expression adjustment can also remove an effect of an active element. The two species represent a single evolutionary comparison. Non-detection cannot exclude locus-specific recruitment. Independent data, calibrated spatial controls and ancestry checks are required before drawing a general evolutionary conclusion.

## Execution record and recovery

Worker return 0. Worker returned normally. The following snapshots changed relative to the reference run — [].

- 2026-12-18T10:58:19.795079+00:00 · self_test · complete Boundary and conditional probability checks passed
- 2026-12-18T10:58:19.795149+00:00 · benchmark · started 
- 2026-12-18T10:58:21.438123+00:00 · benchmark · complete 
- 2026-12-18T10:58:21.438204+00:00 · annotation_h · started 
- 2026-12-18T10:58:31.834774+00:00 · annotation_h · complete 
- 2026-12-18T10:58:31.834888+00:00 · annotation_m · started 
- 2026-12-18T10:58:42.544120+00:00 · annotation_m · complete 
- 2026-12-18T10:58:42.544226+00:00 · genome · started 
- 2026-12-18T10:58:50.940400+00:00 · genome · complete 
- 2026-12-18T10:58:50.940513+00:00 · spatial · started 
- 2026-12-18T10:58:55.919221+00:00 · spatial · complete 
- 2026-12-18T10:58:55.919406+00:00 · external · started 
- 2026-12-18T10:59:05.950561+00:00 · external · complete 
- 2026-12-18T10:59:05.950682+00:00 · outgroups · started 
- 2026-12-18T10:59:31.478284+00:00 · outgroups · complete 
- 2026-12-18T10:59:31.478390+00:00 · controls · started 
- 2026-12-18T10:59:51.201904+00:00 · controls · complete 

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
