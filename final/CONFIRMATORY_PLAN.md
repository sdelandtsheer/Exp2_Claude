# Frozen plan for a confirmatory test on an untouched cohort

Written on 18 December 2026, after the analyses of this run and **before any peak file of the candidate series was
opened**. Only GEO series titles, file types and sample metadata were read (`final/literature/geo_cohort_search.json`).
Nothing below has been executed.

## Why a new cohort

Every result of the present run comes from one human cell line (CT27) and one mouse trophoblast stem cell line, and the
analyses were shaped by earlier looks at the same data. Work order section 4.6.4 asks for a cohort that shares no
material with the data already used.

## Eligibility (decided before reading data)

- Trophoblast stem cells in the stem state; no differentiated or treated samples.
- H3K27ac ChIP-seq, CUT&RUN or CUT&Tag with processed peak calls on hg38 or mm10, or on an assembly with a UCSC
  liftOver chain to these; at least two biological replicates with replicate-level peaks.
- Human: a cell line other than CT27. Mouse: a line other than the discovery line and other than the 129/Sv cells of
  GSE42207. Sample accessions must not overlap GSE200761, GSE200759, GSE208361 or GSE42207.
- Candidate series to be checked against these rules, in this order. Human: GSE204722, GSE236796, GSE209541,
  GSE272428. Mouse: GSE110950, GSE122856, GSE212994, GSE252457. The first eligible series of each species is used;
  no series is dropped after its results are seen.

## Frozen definitions

- Assemblies hg38 and mm10; gene models GENCODE v38 and M25; RepeatMasker tables as in this run; the opportunity
  cohort, fragment rules, gene assignment, near controls (2–5 kb) and far controls (10–25 kb with the three calipers)
  exactly as implemented in `run_exp2.py` and `agent/covariates.py` at the commit of this file.
- Outcome: fragment midpoint inside a replicate-consensus H3K27ac peak (present in at least two replicates). Marks
  other than H3K27ac are not required, because they will often be missing.
- Strata: fragment count (1, 2–4, 5 or more), expression above −1 on the source scale, and nonrepeat acetylation in
  the 50–100 kb annulus measured in the new assay.
- Primary regional estimand: common conditional odds ratio of joint marking. Prediction: above 1.
- Decision statistic for ERV specificity: paired difference R(ERV) − R(near control) per 1,000 pairs, component
  bootstrap with 10,000 draws, seed 20261216. Prediction if ERVs are specifically involved: above 0.
- Secondary: the same with H3K27ac peaks wider than 10 kb removed; ERV minus far control; near minus far control.

## Decision rules

- Regional recurrence is confirmed if the 95% conditional interval of the odds ratio lies above 1 and the
  component-bootstrap interval of the excess lies above 0.
- ERV specificity is supported only if the paired interval and both chromosome jackknife ranges lie above 0.
- Absence of a relevant ERV-specific excess is concluded only if the whole paired interval lies inside −1.0 to +1.0
  per 1,000 pairs. This equivalence region is fixed here; the present run's interval (−0.11 to 3.56) does not meet it.
- Any other outcome is reported as inconclusive. A result that confirms the regional association but not specificity
  is the expected outcome under the conserved-neighborhood explanation.
