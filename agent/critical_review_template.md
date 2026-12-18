# Critical review

Each objection is followed by the analysis that addresses it or by the limitation that records it.

**Ascertainment.** *The cohort keeps only genes with an ERV fragment near both orthologs, and the strata were inspected before this run.* The conditional model fixes both margins within strata, so selection on opportunity does not by itself create an excess; the simulation with permuted labels rejects in {cal_ind_x} of null datasets. The inspection of earlier results is disclosed and all results are labelled exploratory (limitation 1).

**Spatial dependence.** *Neighboring genes share chromatin domains.* Component bootstrap, rotation within chromosomes, chromosome deletion and a simulation with block-correlated marks ({cal_blk_x} rejections) address dependence at the scale of overlapping windows. Longer-range dependence is only partly covered (limitation 11).

**Omitted variables.** *GC content, mappability, gene density and local activity could drive both species' marks.* The cross-fitted model with nine covariates leaves {cf} per 1,000 ({cf_lo} to {cf_hi}); activity measured outside the scoring window leaves a larger excess ({ann_an}). For the ERV-versus-control question the positions are unbalanced, and the balanced subset gives {bal_d}; this is why specificity is called unresolved (limitation 6).

**Circular annotation.** *The nonrepeat activity stratum is built from the same peaks that mark the ERVs, and the near control lies in the same peak.* Both points are confirmed: {same_share_all} of jointly marked position pairs share a peak, and the difference between arms moves from {s_o_d} to {s_na_d} when the activity stratum is dropped. The annulus covariate and the far control remove the circularity at the cost of precision; neither rescues specificity.

**Biological meaning.** *An excess of shared marked neighborhoods is not convergent recruitment.* Agreed. The manuscript title, abstract and discussion describe a regional association, state that the specificity test failed to discriminate, and report ancestry as unresolved. The broad-peak sensitivity ({narrow_or}) is in the abstract.

**Overclaiming.** *The additional ChIP result could be read as replication, the far-control interval as specificity, the rotation p-value as support.* The text states that the human ChIP is from the same cell line, that near controls exceed far controls by almost as much as ERVs do ({far_nf}), and that the rotation test rejects in {pc_im_rot} of simulated datasets without any ERV-specific mechanism.

**Underclaiming.** *The point estimate of the ERV-specific excess is positive under every adjustment.* This is stated in the discussion together with the detectable difference ({mde_direct} per 1,000); the manuscript does not assert equivalence.

**Unverified statements.** Statements about prior studies are limited to what their abstracts, or for the closest study the relevant full-text passages, say. Cell-line identities come from the GEO sample records retrieved on 18 December 2026.

**Residual risk.** A reader could still take the positive regional result as evidence about ERVs because ERVs define the cohort. The regional excess is conditional on ERV opportunity but was not compared with a cohort defined by another sequence class; that comparison (matched non-ERV elements) remains to be done (limitation 13).
