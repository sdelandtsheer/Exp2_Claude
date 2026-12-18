# Exp_2 — final report

**Outcome.** The core program finished with the disposition PROVISIONAL_EXCESS. After the agent analyses the gates stand at G0–G5 PASS, G6 and G7 INDETERMINATE, G8 PASS with recorded exceptions.

**Strongest supported claim.** In human and mouse trophoblast stem cells, orthologous protein-coding genes share an ERV fragment with enhancer-like chromatin within 50 kb more often than fragment supply, local nonrepeat activity and expression predict: {main_both} of {main_N} pairs against {main_exp} expected, conditional odds ratio {main_or} ({main_lo}–{main_hi}), excess {boot} per 1,000 pairs ({boot_lo} to {boot_hi}; component bootstrap).

**Main competing explanation, not excluded.** Conserved active neighborhoods that label whatever sequence lies in them. Matched nonrepeat positions 2–5 kb away show a similar excess ({mctl_both} against {mctl_exp}); the paired ERV-minus-control difference is {s_o_d} per 1,000 ({s_o_d_lo} to {s_o_d_hi}); {same_share_all} of jointly marked ERV–control position pairs lie within a single peak; the excess falls to an odds ratio of {narrow_or} ({narrow_lo}–{narrow_hi}) without acetylation peaks wider than 10 kb.

**Not supported.** ERV specificity (unresolved, minimum detectable difference about {mde_direct} per 1,000) and independent origin of the elements ({aj_sep} of {main_both} jointly marked pairs with two-sided support; {aj_same} involve the same ancestral sequence; {aj_unres} unresolved).

**Paths.** Manuscript `final/manuscript.md` and `final/manuscript.pdf`; supplement `final/supplement.md`; gates `final/gates.tsv`; claim ledger `final/claim_ledger.tsv`; provenance `final/provenance.tsv`; limitations `final/limitations.md`; critical review `final/CRITICAL_REVIEW.md`; frozen plans `final/FROZEN_PLAN.md`, `final/CONFIRMATORY_PLAN.md`; recovery record `final/RECOVERY.md`; core report as written by the program `final/core_REPORT.md`; figures and source tables `final/figures/`; result tables `final/tables/`; logs `final/logs/`.

## Gates

{tab_gates}

## Disposition of the agent tasks (work order sections 4.5, 4.6 and 5)

| Task | Disposition | Result |
|---|---|---|
| Section 8 audit program | done, unchanged program | screen excess {boot} [{boot_lo}, {boot_hi}]; paired difference {hist} [{hist_lo}, {hist_hi}] (2,000 draws) and {s_o_d} [{s_o_d_lo}, {s_o_d_hi}] (10,000 draws); rotation p {rot_p} and {rot_p_spec} |
| 5A.1 independent recomputation | done | all {h_frag} human and {m_frag} mouse fragment rows, the cohort and the primary statistic reproduced; enumeration checks pass |
| 5A.2 attrition and record audit | done | `final/tables/attrition.tsv`; 100 deterministic records per species agree (both strands represented) |
| 5A.3 fragments, TSS, overlap rule | done | odds ratios {merge_or} (merged), {tx_or} (transcript TSS); overlap rule changes {flip_total} call; broad peaks removed {narrow_or} |
| 5A.4 covariates and balance | done with one substitution | near controls unbalanced in GC ({smd_h_gc}/{smd_m_gc}) and mappability ({smd_h_map}/{smd_m_map}); mouse mappability from the mm9 track at lifted positions; read length unverified |
| 5A.5 provenance of additional ChIP | done | human ChIP is from the discovery cell line (CT27); mouse ChIP from a different line; no replicate-level peaks were used |
| 5B component bootstrap, rotation | done (audit program) | {comp} components, largest {comp_max}; {rot_move} of rows movable |
| 5B penalised cross-fitted model | done | residual product {cf} [{cf_lo}, {cf_hi}] per 1,000 on {cf_pairs} pairs |
| 5B simulations | done | conditional test rejects {cal_ind_x} / {cal_blk_x} of nulls; paired bootstrap coverage {pc_ind_cov} to {pc_im_cov}; rotation of the difference rejects {pc_im_rot} under a shared effect with unequal arms |
| 5B non-ERV transposable-element and non-placental comparators | not done | no comparable matched series was assembled within the run; recorded as unavailable |
| 4.6.1 farther control | done | {far_pairs} gene pairs on common support; ERV minus far {far_ef} [{far_ef_lo}, {far_ef_hi}]; near minus far {far_nf} [{far_nf_lo}, {far_nf_hi}]; balance passes (largest standardized difference {far_smd}) |
| 4.6.2 annulus background | done | excess {ann_an} (discovery assay) and {ann_ax} (additional ChIP) per 1,000 on {ann_pairs} pairs; paired difference {annd_an} [{annd_an_lo}, {annd_an_hi}] |
| 4.6.3 null with shared activation | done | generator mean difference {pc_sh_mean} (SD {pc_sh_sd}); observed {contrast} is {z_obs} SD above it |
| 4.6.4 untouched cohort | not scored | candidate series recorded; plan frozen in `final/CONFIRMATORY_PLAN.md`; all results exploratory |
| 5C ancestry | done with chains to eight genomes | unresolved for {par_h_unres_pct} (human) and {par_m_unres_pct} (mouse) of fragments; reciprocal return tested for hg38–mm10 only; Zoonomia alignments not used |
| 5D contact data | not done | optional; only a raw Hi-C archive is offered for GSE237677 |
| Literature audit | partial | PubMed ({lit_Q1}, {lit_Q2}, {lit_Q3}, {lit_Q4} records; {lit_Q1r}, {lit_Q2r}, {lit_Q3r}, {lit_Q4r} from 2023) and Crossref searched; Europe PMC search and citation lists not retrieved; no study testing the same claim found among {lit_screened} screened records; novelty unresolved |
| Final audit | done | exact rerun: {rerun_pass} of {rerun_files} files identical; offline empty-cache run writes a failure report |

## Execution record

Four executions of the core program are kept under `runs/`. The first three stopped at the benchmark stage for network reasons (`final/RECOVERY.md`); the fourth, `runs/20261218T105819740430Z`, is the analysed run. Its event journal, input ledger and integrity ledger are in that folder. Six large intermediate tables of each run are not stored in version control; their digests are in the integrity ledger and they are regenerated by the program.

No result was selected among runs: only one run completed, and the exact rerun reproduces it.
