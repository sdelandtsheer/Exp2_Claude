# Technical supplement

Supplement to "Recurrent enhancer-like chromatin at endogenous retroviruses near orthologous trophoblast genes is a regional association". All tables are rendered from the result files by `agent/report.py`.

## S1. Gates

Thresholds, provenance and next actions are in `final/gates.tsv`.

{tab_gates_short}

## S2. The twelve published gene pairs

Distances (bp) from the strand-aware gene start to the nearest selected active element, as recomputed from the authors' tables. No sample label was filled in from memory.

{tab_bench}

## S3. Attrition

{tab_att}

## S4. Sensitivity refits of the primary screen (independent implementation)

Calling marks by at least 50% interval overlap changed the call of {flip_total} fragment in total. The reason is geometric: a peak that contains a fragment's midpoint and extends beyond one end of the fragment covers at least half of it, and peaks (median width above 6 kb) are much longer than fragments.

{tab_ref}

## S5. Null calibration

One thousand simulated datasets per scenario, 1,000 bootstrap draws and 999 rotations inside each, seed 20261216. `target` is the value against which coverage is scored: 1 for an odds ratio under a null, 0 for an excess or a difference under a null or with exchangeable arms, and the generator's own mean where the generator implies a nonzero value. Generator parameters: block standard deviations fitted to the observed within-block clustering; cross-species correlation of the effects ρ = {sim_rho}; the large-sample population difference of the shared generator is {sim_pop} per 1,000, against a simulated mean of {pc_sh_mean}. The rotation test is flagged unreliable as a test of ERV specificity: with unequal arm prevalences it rejects in {pc_im_rot} of datasets that contain no ERV-specific mechanism.

{tab_cal}

## S6. Conditioning sets and annulus background

Pairs with callable 50–100 kb annuli in both species and both assays: {ann_pairs} of {main_N}. {ann_overlap} of gene annuli overlap the 50 kb window of another cohort gene, so the annulus covariate is not independent between neighbors; intervals with components linked at 200 kb are shown beside those linked at 100 kb.

{tab_ann}

## S7. Covariate balance of ERV and control positions

Standardized differences above 0.1 in absolute value trigger the adjusted analysis (the covariate-balanced subset in the main text) and a confounding warning.

{tab_bal}

## S8. Ancestry: branch support and tiers

{tab_branch}

{tab_tier}

## S9. Data versions and checksums

All 22 inputs of the core program equal the digests pinned in the program, so no version drift relative to the reference snapshot occurred. Twelve were downloaded by the program; ten were requested once directly from the same addresses after repeated transient gateway errors and accepted only on digest equality (`final/RECOVERY.md`). A further {n_ext} public files were retrieved for the additional analyses; their addresses, sizes and SHA-256 digests are in `final/provenance.tsv`. The integrity ledger of the core run is `runs/20261218T105819740430Z/integrity.tsv`; the manifest of the reporting package is `final/MANIFEST.sha256`.

## S10. Failed attempts and substitutions

- Runs 1 to 3 of the core program stopped at the benchmark stage (network refusal, then gateway errors); they are kept as provenance and were not used.
- No mm10 mappability track exists at the permitted download host (`/gbdb/mm10/hoffmanMappability/k50.Umap.MultiTrackMappability.bw` returned 404). The CRG 50-mer alignability track of mm9 was used at lifted positions instead; scales are compared within a genome only.
- Europe PMC topic search and citing-article lists could not be retrieved in this session; PubMed and Crossref were searched, and the PubMed similar-article list of the closest prior study was screened ({lit_screened} records in the evidence table).
- Contact data (GSE237677) were not analysed; the series offers only a raw archive of Hi-C files and the analysis was optional.
- No untouched cohort was scored. Candidate series are listed in `final/literature/geo_cohort_search.json` and a frozen plan in `final/CONFIRMATORY_PLAN.md`.
- A first draft of the parsimony classes called a locus with no callable genome outside its lineage "present before the split" (the cost-free history); the rule was corrected to "unresolved" before any result was read, and a fixture test preserves the case.

## S11. Missing observations

Unknown alignment states are never read as absence. Annuli truncated by a chromosome end or with fewer than 10 kb of callable sequence are missing, and models that use them are fitted on the subset with complete data in both species. ERV positions without a mappability value (319 mouse positions) cannot pass the mappability caliper. Mouse midpoints without a unique mm9 position ({chip_unresolved}) are excluded from the ChIP comparison.

## S12. Multiple testing

No list of loci or pathways is presented as a discovery, so no Benjamini–Hochberg adjustment applies. The sensitivity analyses are shown in full and none is promoted over the primary statistic.

## S13. Software

{tab_env}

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
