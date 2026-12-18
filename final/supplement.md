# Technical supplement

Supplement to "Recurrent enhancer-like chromatin at endogenous retroviruses near orthologous trophoblast genes is a regional association". All tables are rendered from the result files by `agent/report.py`.

## S1. Gates

Thresholds, provenance and next actions are in `final/gates.tsv`.

| gate | status | metric | effect_on_claims |
|---|---|---|---|
| G0 Integrity | PASS | 22 of 22 core inputs equal the pinned SHA-256; self-test passed; audit copy verified against the integrity ledger (34 files, 0 mismatches); exact rerun: 26 of 26 tables and summaries identical; offline empty-cache run wrote a TECHNICAL_FAILURE report (exit code 2) | analysis may be interpreted |
| G1 Reproduction | PASS | 12 shared rows including ZFP42; 0 rows within 2 bp of the 50 kb threshold; 53 ambiguous joined rows removed (15,341 to 15,288) | benchmark reproduced; it is not itself evidence of convergence (12 observed against 15.0 expected) |
| G2 Comparable data | PASS | hg38 and mm10 dictionaries valid; six peak sets verified (human 7,764/31,620/13,911, mouse 15,310/25,543/10,407 peaks); independent re-implementation reproduces all 119,873 human and 185,250 mouse fragment rows | genome-wide analysis allowed |
| G3 Estimability | PASS | 9,678 pairs in 125 strata; finite conditional odds ratio; independent recomputation agrees (expectation to 1e-13, odds ratio to 1e-12); enumeration of degenerate, rare and noncentral tables agrees | model estimates reported |
| G4 Screen | PASS | odds ratio 1.62 (95% conditional limits 1.29 to 2.02); non-overlapping windows 168 observed against 143.0 expected | provisional directional screen: excess |
| G5 Robustness | PASS | chromosome jackknife ranges 1.20 to 6.52 (human) and 1.85 to 5.86 (mouse) per 1,000; 41 of 41 chromosome deletions keep a positive excess; component bootstrap +3.86 [1.97, 5.80]; nominal 5% conditional test rejects 5.4% and 3.7% of null datasets; additional ChIP odds ratio 1.27 (1.11 to 1.47); leaving out any of 20 repeat names gives 3.66 to 4.01. Qualification: without H3K27ac peaks wider than 10 kb the odds ratio is 1.24 (0.92 to 1.65), and the excess ranges from +3.8 to +11.9 per 1,000 across conditioning sets | regional recurrence supported under the screen model, with stated dependence on broad acetylation domains and on conditioning; the human ChIP track is from the same cell line as the discovery assay, so no replication is claimed |
| G6 ERV specificity | INDETERMINATE | direct difference +1.72 [−0.11, 3.56] per 1,000 (calibrated: coverage 95.6% to 95.2%); chromosome ranges −0.54 to 3.97 and −0.46 to 3.89; jointly positive controls 226; same peak for 98.7% (human) and 98.9% (mouse) of jointly marked position pairs; double-discordant pairs 20; contrasts under the three adjustments +1.72, +0.96, +0.72; near controls unbalanced (GC +0.36/+0.20, mappability −0.13/−0.45 standardized differences), balanced subset +0.07 [−1.99, 2.10]; minimum detectable difference 2.7 per 1,000 | claims restricted to recurrence in chromatin-marked neighborhoods; neither ERV specificity nor its absence is claimed |
| G7 Independent origins | INDETERMINATE | 0 of 254 jointly marked pairs have two-sided support for separate post-split gains; 35 involve the same ancestral sequence; 219 unresolved; 89% (human) and 97% (mouse) of fragments unresolved; no post-split gain is placed at gain cost 5; tier screens not estimable (52 pairs at equal costs) | ancestry unresolved and underpowered; no statement about independent recruitment |
| G8 Publication audit | PASS | 24 DOIs resolved, none retracted; plan history disclosed; exact rerun passes; primary numbers reproduced by a second implementation; required files present. Exceptions recorded: Europe PMC topic search and citation lists not retrieved (novelty unresolved, no priority claimed); no untouched cohort scored (all results exploratory); read length of the CUT&Tag libraries not verified | manuscript candidate at the claim level of a regional association; not submitted anywhere |

## S2. The twelve published gene pairs

Distances (bp) from the strand-aware gene start to the nearest selected active element, as recomputed from the authors' tables. No sample label was filled in from memory.

| hname | h | hdist | m | mname | mdist |
|---|---|---|---|---|---|
| TRIM27 | ENSG00000204713 | 1275 | ENSMUSG00000021326 | Trim27 | 40558 |
| MYOF | ENSG00000138119 | 43949 | ENSMUSG00000048612 | Myof | 24127 |
| BCAT1 | ENSG00000060982 | 2727 | ENSMUSG00000030268 | Bcat1 | 4711 |
| SRGAP1 | ENSG00000196935 | 40773 | ENSMUSG00000020121 | Srgap1 | 33891 |
| ZFP42 | ENSG00000179059 | 25934 | ENSMUSG00000051176 | Zfp42 | 38203 |
| IGSF23 | ENSG00000216588 | 20645 | ENSMUSG00000040498 | 2210010C17Rik | 21483 |
| KRCC1 | ENSG00000172086 | 37130 | ENSMUSG00000053012 | Krcc1 | 4198 |
| LY6E | ENSG00000160932 | 786 | ENSMUSG00000022587 | Ly6e | 48652 |
| SLC44A3 | ENSG00000143036 | 37442 | ENSMUSG00000039865 | Slc44a3 | 5834 |
| KCTD14 | ENSG00000151364 | 617 | ENSMUSG00000051727 | Kctd14 | 11673 |
| THRSP | ENSG00000151365 | 16975 | ENSMUSG00000035686 | Thrsp | 45277 |
| HIGD1A | ENSG00000181061 | 3074 | ENSMUSG00000038412 | Higd1a | 22361 |

## S3. Attrition

| level | step | n |
|---|---|---|
| gene pairs | BioMart ortholog rows | 78918 |
| gene pairs | one-to-one ortholog identifiers | 16496 |
| gene pairs | joined expression rows (source multiplicity kept) | 15341 |
| gene pairs | unambiguous joined pairs | 15288 |
| gene pairs | both genes autosomal protein-coding in GENCODE v38 / M25 | 14740 |
| gene pairs | human gene has an eligible ERV fragment within 50 kb | 10416 |
| gene pairs | mouse gene has an eligible ERV fragment within 50 kb | 12133 |
| gene pairs | two-sided opportunity cohort (primary) | 9678 |
| gene pairs | jointly marked (primary observed count) | 254 |
| gene pairs | matched near control in both species | 9176 |
| gene pairs | callable on both additional ChIP tracks | 9669 |
| gene pairs | non-overlapping 50 kb windows (deterministic thinning) | 5843 |
| gene pairs | two-sided short-gap eligibility | 158 |
| human fragments | RepeatMasker rows on autosomes | 5006091 |
| human fragments | LTR rows of ERV1, ERVK or ERVL | 317347 |
| human fragments | at least 100 bp | 271937 |
| human fragments | assigned to a unique nearest coding TSS (<100 kb, >2 kb from any start) | 119873 |
| human fragments | within 50 kb | 83606 |
| human fragments | in a cohort gene | 62700 |
| human fragments | with a matched near control | 68412 |
| human fragments | marked (H3K27ac and H3K4me1 without H3K4me3), within 50 kb | 1917 |
| human fragments | outgroup screen: aligned_midpoint | 50638 |
| human fragments | outgroup screen: unresolved | 31870 |
| human fragments | outgroup screen: short_gap_candidate | 1098 |
| mouse fragments | RepeatMasker rows on autosomes | 4670747 |
| mouse fragments | LTR rows of ERV1, ERVK or ERVL | 450674 |
| mouse fragments | at least 100 bp | 361394 |
| mouse fragments | assigned to a unique nearest coding TSS (<100 kb, >2 kb from any start) | 185250 |
| mouse fragments | within 50 kb | 138176 |
| mouse fragments | in a cohort gene | 83266 |
| mouse fragments | with a matched near control | 120928 |
| mouse fragments | marked (H3K27ac and H3K4me1 without H3K4me3), within 50 kb | 7275 |
| mouse fragments | outgroup screen: unresolved | 109311 |
| mouse fragments | outgroup screen: aligned_midpoint | 25644 |
| mouse fragments | outgroup screen: short_gap_candidate | 3221 |

## S4. Sensitivity refits of the primary screen (independent implementation)

Calling marks by at least 50% interval overlap changed the call of 1 fragment in total. The reason is geometric: a peak that contains a fragment's midpoint and extends beyond one end of the fragment covers at least half of it, and peaks (median width above 6 kb) are much longer than fragments.

| variant | N | H | M | both | expected | OR | lo95 | hi95 | p_two | excess_per_1000 |
|---|---|---|---|---|---|---|---|---|---|---|
| baseline (independent implementation) | 9678 | 664 | 1966 | 254 | 217 | 1.62 | 1.29 | 2.02 | 2.62e-05 | 3.86 |
| adjacent same-name same-strand fragments within 100 bp merged | 9694 | 666 | 1972 | 257 | 219 | 1.64 | 1.31 | 2.06 | 1.45e-05 | 3.95 |
| modal protein-coding transcript start as TSS | 9721 | 673 | 1994 | 257 | 222 | 1.57 | 1.25 | 1.96 | 8.09e-05 | 3.61 |
| marks called by at least 50% interval overlap | 9678 | 664 | 1966 | 254 | 217 | 1.62 | 1.29 | 2.02 | 2.62e-05 | 3.86 |
| H3K27ac peaks wider than 10 kb removed | 9678 | 506 | 1218 | 102 | 92.3 | 1.24 | 0.917 | 1.65 | 0.169 | 1.01 |
| gene pairs with another coding TSS within 2 kb removed | 8399 | 599 | 1756 | 242 | 203 | 1.73 | 1.36 | 2.19 | 4.88e-06 | 4.59 |

## S5. Null calibration

One thousand simulated datasets per scenario, 1,000 bootstrap draws and 999 rotations inside each, seed 20261216. `target` is the value against which coverage is scored: 1 for an odds ratio under a null, 0 for an excess or a difference under a null or with exchangeable arms, and the generator's own mean where the generator implies a nonzero value. Generator parameters: block standard deviations fitted to the observed within-block clustering; cross-species correlation of the effects ρ = 0.24; the large-sample population difference of the shared generator is +0.23 per 1,000, against a simulated mean of +0.19. The rotation test is flagged unreliable as a test of ERV specificity: with unequal arm prevalences it rejects in 50.1% of datasets that contain no ERV-specific mechanism.

| scenario | cohort | procedure | target | mean_estimate | sd_estimate | rejection_rate | coverage | verdict |
|---|---|---|---|---|---|---|---|---|
| independent | primary | screen/exact | 1 | 1 | 0.119 | 0.054 | 0.946 | passes |
| independent | primary | screen/bootstrap | 0 | -0.0188 | 0.92 | 0.066 | 0.934 | passes |
| blocks | primary | screen/exact | 1 | 0.999 | 0.117 | 0.037 | 0.963 | passes |
| blocks | primary | screen/bootstrap | 0 | -0.0489 | 0.866 | 0.045 | 0.955 | passes |
| or2 | primary | screen/exact | 2 | 2.01 | 0.221 | 1 | 0.958 | passes |
| or2 | primary | screen/bootstrap | 5.66 | 5.66 | 0.929 | 1 | 0.952 | passes |
| independent | matched | paired/bootstrap | 0 | -0.0129 | 0.85 | 0.044 | 0.956 | passes |
| independent | matched | paired/rotation | 0 |  |  | 0.05 |  | passes |
| blocks | matched | paired/bootstrap | 0 | 0.0202 | 0.875 | 0.05 | 0.95 | passes |
| blocks | matched | paired/rotation | 0 |  |  | 0.046 |  | passes |
| shared | matched | paired/bootstrap | 0.191 | 0.191 | 0.913 | 0.048 | 0.952 | passes |
| shared | matched | paired/rotation | 0 |  |  | 0.056 |  | passes |
| shared_swap | matched | paired/bootstrap | 0 | 0.00343 | 0.952 | 0.055 | 0.945 | passes |
| shared_swap | matched | paired/rotation | 0 |  |  | 0.07 |  | passes |
| shared_imbalance | matched | paired/bootstrap | 2.08 | 2.08 | 1.11 | 0.063 | 0.937 | passes |
| shared_imbalance | matched | paired/rotation | 0 |  |  | 0.501 |  | unreliable |

## S6. Conditioning sets and annulus background

Pairs with callable 50–100 kb annuli in both species and both assays: 9,488 of 9,678. 79% of gene annuli overlap the 50 kb window of another cohort gene, so the annulus covariate is not independent between neighbors; intervals with components linked at 200 kb are shown beside those linked at 100 kb.

| model | pairs | both | expected | OR | lo95 | hi95 | excess_per_1000_reach100kb | interval_reach100kb | interval_reach200kb | direct | direct_interval |
|---|---|---|---|---|---|---|---|---|---|---|---|
| original strata | 9488 | 248 | 212 | 1.59 | 1.27 | 1.99 | 3.76 | [1.83930492040083, 5.642651910116305] | [1.9574858281118435, 5.661748545271899] | 1.78 | [-0.10271212212268198, 3.6797738087073695] |
| omit local activity | 9488 | 248 | 163 | 2.12 | 1.77 | 2.53 | 8.99 | [6.413207260902766, 11.375066953441642] | [6.753176867868094, 11.410488948729421] | 0.87 | [-1.3294851370594651, 3.087593582689682] |
| opportunity bins alone | 9488 | 248 | 136 | 2.6 | 2.18 | 3.08 | 11.9 | [9.168992579642733, 14.501871977490698] | [9.328614744727084, 14.505674096383725] | 0.574 | [-1.7429139704237053, 2.9503227189994097] |
| annulus activity, discovery assay | 9488 | 248 | 176 | 1.91 | 1.58 | 2.29 | 7.55 | [5.0127683822968585, 9.743436733821577] | [5.268149122513344, 9.941402319408926] | 1.29 | [-0.910924829931747, 3.484504990954065] |
| annulus activity, additional ChIP | 9488 | 248 | 172 | 1.97 | 1.64 | 2.37 | 8.03 | [5.549093412134199, 10.33427284123127] | [5.785181726412062, 10.392555181101091] | 1.15 | [-1.000395433776966, 3.344478221331578] |

## S7. Covariate balance of ERV and control positions

Standardized differences above 0.1 in absolute value trigger the adjusted analysis (the covariate-balanced subset in the main text) and a confounding warning.

| species | comparison | covariate | n | mean_erv | mean_control | std_diff |
|---|---|---|---|---|---|---|
| h | ERV vs near control (2-5 kb), all matched | GC fraction | 68412 | 0.445 | 0.42 | 0.355 |
| h | ERV vs near control (2-5 kb), all matched | mappability | 68412 | 0.924 | 0.946 | -0.128 |
| h | ERV vs near control (2-5 kb), all matched | distance to TSS | 68412 | 2.24e+04 | 2.23e+04 | 0.00704 |
| h | ERV vs near control, far-matched subset | GC fraction | 7288 | 0.437 | 0.421 | 0.246 |
| h | ERV vs near control, far-matched subset | mappability | 7288 | 0.979 | 0.964 | 0.138 |
| h | ERV vs near control, far-matched subset | distance to TSS | 7288 | 8.71e+03 | 8.7e+03 | 0.00381 |
| h | ERV vs far control (10-25 kb), calipers | GC fraction | 7288 | 0.437 | 0.433 | 0.0716 |
| h | ERV vs far control (10-25 kb), calipers | mappability | 7288 | 0.979 | 0.981 | -0.0183 |
| h | ERV vs far control (10-25 kb), calipers | distance to TSS | 7288 | 8.71e+03 | 8.54e+03 | 0.0623 |
| m | ERV vs near control (2-5 kb), all matched | GC fraction | 120928 | 0.44 | 0.428 | 0.202 |
| m | ERV vs near control (2-5 kb), all matched | mappability | 120928 | 0.788 | 0.903 | -0.447 |
| m | ERV vs near control (2-5 kb), all matched | distance to TSS | 120928 | 2.07e+04 | 2.06e+04 | 0.00625 |
| m | ERV vs near control, far-matched subset | GC fraction | 13022 | 0.44 | 0.433 | 0.128 |
| m | ERV vs near control, far-matched subset | mappability | 13022 | 0.956 | 0.937 | 0.125 |
| m | ERV vs near control, far-matched subset | distance to TSS | 13022 | 8.54e+03 | 8.54e+03 | -0.00141 |
| m | ERV vs far control (10-25 kb), calipers | GC fraction | 13022 | 0.44 | 0.439 | 0.0216 |
| m | ERV vs far control (10-25 kb), calipers | mappability | 13022 | 0.956 | 0.96 | -0.0346 |
| m | ERV vs far control (10-25 kb), calipers | distance to TSS | 13022 | 8.54e+03 | 8.42e+03 | 0.0431 |

## S8. Ancestry: branch support and tiers

| species | by | group | fragments | other_P | other_E | other_U | out_P | out_E | gain1_post_split_gain | gain1_pre_split_presence | gain1_unresolved | gain2_post_split_gain | gain5_post_split_gain | shared_evidence |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| h | all | all | 83606 | 2279 | 322 | 80426 | 7601 | 2411 | 613 | 8615 | 74378 | 237 | 0 | 4353 |
| h | family | ERV1 | 44443 | 435 | 258 | 43602 | 1219 | 1742 | 392 | 1442 | 42609 | 133 | 0 | 841 |
| h | family | ERVK | 3590 | 0 | 25 | 3562 | 4 | 217 | 197 | 4 | 3389 | 103 | 0 | 0 |
| h | family | ERVL | 35573 | 1844 | 39 | 33262 | 6378 | 452 | 24 | 7169 | 28380 | 1 | 0 | 3512 |
| h | divergence tertile | high | 27755 | 1687 | 9 | 25697 | 5862 | 82 | 6 | 6542 | 21207 | 0 | 0 | 2713 |
| h | divergence tertile | low | 27904 | 54 | 230 | 27569 | 94 | 1420 | 535 | 133 | 27236 | 230 | 0 | 162 |
| h | divergence tertile | mid | 27947 | 538 | 83 | 27160 | 1645 | 909 | 72 | 1940 | 25935 | 7 | 0 | 1478 |
| h | marked | 0 | 81689 | 2236 | 316 | 78572 | 7482 | 2347 | 599 | 8470 | 72620 | 235 | 0 | 4271 |
| h | marked | 1 | 1917 | 43 | 6 | 1854 | 119 | 64 | 14 | 145 | 1758 | 2 | 0 | 82 |
| m | all | all | 138176 | 2534 | 1075 | 133890 | 1437 | 592 | 793 | 3128 | 134255 | 296 | 0 | 5489 |
| m | family | ERV1 | 20871 | 413 | 152 | 20238 | 190 | 71 | 118 | 496 | 20257 | 45 | 0 | 1022 |
| m | family | ERVK | 84471 | 399 | 756 | 82904 | 260 | 413 | 568 | 514 | 83389 | 216 | 0 | 406 |
| m | family | ERVL | 32834 | 1722 | 167 | 30748 | 987 | 108 | 107 | 2118 | 30609 | 35 | 0 | 4061 |
| m | divergence tertile | high | 45843 | 2320 | 181 | 42963 | 1315 | 107 | 99 | 2854 | 42890 | 25 | 0 | 5149 |
| m | divergence tertile | low | 46192 | 27 | 477 | 45574 | 16 | 266 | 420 | 34 | 45738 | 186 | 0 | 31 |
| m | divergence tertile | mid | 46141 | 187 | 417 | 45353 | 106 | 219 | 274 | 240 | 45627 | 85 | 0 | 309 |
| m | marked | 0 | 130901 | 2408 | 1033 | 126835 | 1368 | 557 | 756 | 2972 | 127173 | 286 | 0 | 5196 |
| m | marked | 1 | 7275 | 126 | 42 | 7055 | 69 | 35 | 37 | 156 | 7082 | 10 | 0 | 293 |

| tier | h_fragments | m_fragments | N | H | M | both | expected | OR | lo95 | hi95 | note |
|---|---|---|---|---|---|---|---|---|---|---|---|
| all eligible fragments | 8.36e+04 | 1.38e+05 | 9678 | 664 | 1.97e+03 | 254 | 217 | 1.62 | 1.29 | 2.02 |  |
| shared-ancestry evidence removed | 7.93e+04 | 1.33e+05 | 9462 | 631 | 1.88e+03 | 237 | 200 | 1.63 | 1.29 | 2.04 |  |
| shared-ancestry evidence only | 4.35e+03 | 5.49e+03 | 1833 | 48 | 129 | 7 | 6.2 | 1.23 | 0.387 | 3.53 | low-information sensitivity |
| callable empty site in the other lineage | 322 | 1.08e+03 | 45 | 1 | 5 | 0 | 0 |  |  |  | low-information sensitivity |
| post-split gain, gain1 | 613 | 793 | 52 | 1 | 3 | 0 | 0 |  |  |  | low-information sensitivity |
| post-split gain, gain2 | 237 | 296 | 9 | 0 | 0 | 0 | 0 |  |  |  | low-information sensitivity |
| post-split gain, gain5 |  |  | 0 |  |  |  |  |  |  |  | no two-sided opportunities |
| post-split gain, precise_loss_costly | 730 | 1.26e+03 | 94 | 1 | 6 | 0 | 0 |  |  |  | low-information sensitivity |

## S9. Data versions and checksums

All 22 inputs of the core program equal the digests pinned in the program, so no version drift relative to the reference snapshot occurred. Twelve were downloaded by the program; ten were requested once directly from the same addresses after repeated transient gateway errors and accepted only on digest equality (`final/RECOVERY.md`). A further 13 public files were retrieved for the additional analyses; their addresses, sizes and SHA-256 digests are in `final/provenance.tsv`. The integrity ledger of the core run is `runs/20261218T105819740430Z/integrity.tsv`; the manifest of the reporting package is `final/MANIFEST.sha256`.

## S10. Failed attempts and substitutions

- Runs 1 to 3 of the core program stopped at the benchmark stage (network refusal, then gateway errors); they are kept as provenance and were not used.
- No mm10 mappability track exists at the permitted download host (`/gbdb/mm10/hoffmanMappability/k50.Umap.MultiTrackMappability.bw` returned 404). The CRG 50-mer alignability track of mm9 was used at lifted positions instead; scales are compared within a genome only.
- Europe PMC topic search and citing-article lists could not be retrieved in this session; PubMed and Crossref were searched, and the PubMed similar-article list of the closest prior study was screened (105 records in the evidence table).
- Contact data (GSE237677) were not analysed; the series offers only a raw archive of Hi-C files and the analysis was optional.
- No untouched cohort was scored. Candidate series are listed in `final/literature/geo_cohort_search.json` and a frozen plan in `final/CONFIRMATORY_PLAN.md`.
- A first draft of the parsimony classes called a locus with no callable genome outside its lineage "present before the split" (the cost-free history); the rule was corrected to "unresolved" before any result was read, and a fixture test preserves the case.

## S11. Missing observations

Unknown alignment states are never read as absence. Annuli truncated by a chromosome end or with fewer than 10 kb of callable sequence are missing, and models that use them are fitted on the subset with complete data in both species. ERV positions without a mappability value (319 mouse positions) cannot pass the mappability caliper. Mouse midpoints without a unique mm9 position (383) are excluded from the ChIP comparison.

## S12. Multiple testing

No list of loci or pathways is presented as a discovery, so no Benjamini–Hochberg adjustment applies. The sensitivity analyses are shown in full and none is promoted over the primary statistic.

## S13. Software

| component | version |
|---|---|
| python | 3.13.18 |
| platform | Linux-6.18.44-fc-v2836-x86_64-with-glibc2.39 |
| numpy | 2.5.3 |
| pandas | 3.0.5 |
| scipy | 1.18.1 |
| matplotlib | 3.11.2 |
| py2bit | 1.0.2 (analysis environment) |
| pyBigWig | 0.3.30 (analysis environment) |
| pandoc | pandoc 3.1.3 |
| core program | Python standard library only |

## S14. Regenerating every table

```
python run_exp2.py                       # core tables in runs/<timestamp>/ (offline: EXP2_OFFLINE=1)
python audit/20261218_validation/validation.py
python agent/replicate.py                # replication.json, attrition.tsv, sensitivity_refits.tsv, audit_records_*.tsv
python agent/nulls.py 1000               # null_calibration.*
python agent/covariates.py               # covariate_balance.tsv, covariates.json, annulus_models.tsv, position_covariates_*.tsv.gz
python agent/ancestry.py                 # ancestry_states.tsv.gz, branch_support.tsv, ancestry_tiers.tsv, ancestry_joint_pairs.tsv
python agent/synthesis.py                # balanced_near.json, gate_metrics.json, provenance.tsv
python agent/report.py                   # claim_ledger.tsv, gates.tsv, manuscript.md, supplement.md, REPORT.md
python -m pytest tests                   # fixtures
```
