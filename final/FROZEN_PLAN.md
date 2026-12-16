# Frozen plan

Written 2026-12-16 (UTC), after the first execution stopped at the benchmark stage and before any genome-wide
input was available to this run. The reference figures of section 8 of the work order had been read; the work
order itself states that the benchmark and the broad screen were inspected during its development. Everything
below is therefore exploratory, as section 3 of the work order requires.

## Digests

| Object | SHA-256 |
|---|---|
| `AGENTS.md` (work order, protocol 1.1) | `7c28bd9789a615451f7ba9400e565fc6cd86ae0c8e2f89f4aab1e80c275e2c0a` |
| `run_exp2.py` (extracted from the appendix; identical to the supplied copy) | `351ee379c555dc8a45aadb537a9e2690981ee54d8299b50cce4ec4f995ff01a6` |

## Inputs planned by the program (22)

| Key | URL |
|---|---|
| `hrna` | https://raw.githubusercontent.com/MBrancoLab/Frost_2022_hTroph/main/Comparative_analysis/hTSC_RNA_RPKM.txt.gz |
| `mrna` | https://raw.githubusercontent.com/MBrancoLab/Frost_2022_hTroph/main/Comparative_analysis/mTSC_RNA_RPKM.txt.gz |
| `orth` | https://raw.githubusercontent.com/MBrancoLab/Frost_2022_hTroph/main/Comparative_analysis/orthologous_genes.txt.gz |
| `human` | https://raw.githubusercontent.com/MBrancoLab/Frost_2022_hTroph/main/Annotations/H3K27ac_TEs.bed |
| `mouse` | https://raw.githubusercontent.com/MBrancoLab/Frost_2022_hTroph/main/Comparative_analysis/mTSC_H3K27ac_TEs.bed |
| `hH3K27ac` | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE200nnn/GSE200761/suppl/GSE200761_hTSC_CutTag_H3K27ac_peaks.bed.gz |
| `hH3K4me1` | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE200nnn/GSE200761/suppl/GSE200761_hTSC_CutTag_H3K4me1_peaks.bed.gz |
| `hH3K4me3` | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE200nnn/GSE200761/suppl/GSE200761_hTSC_CutTag_H3K4me3_peaks.bed.gz |
| `hrmsk` | https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz |
| `hsizes` | https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes |
| `mH3K27ac` | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE200nnn/GSE200761/suppl/GSE200761_mTSC_CutTag_H3K27ac_peaks.bed.gz |
| `mH3K4me1` | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE200nnn/GSE200761/suppl/GSE200761_mTSC_CutTag_H3K4me1_peaks.bed.gz |
| `mH3K4me3` | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE200nnn/GSE200761/suppl/GSE200761_mTSC_CutTag_H3K4me3_peaks.bed.gz |
| `mrmsk` | https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/rmsk.txt.gz |
| `msizes` | https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.chrom.sizes |
| `hgtf` | https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/gencode.v38.annotation.gtf.gz |
| `mgtf` | https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz |
| `hchain` | https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToRheMac10.over.chain.gz |
| `mchain` | https://hgdownload.soe.ucsc.edu/goldenPath/mm10/liftOver/mm10ToRn6.over.chain.gz |
| `h_external` | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE208nnn/GSE208361/suppl/GSE208361_hTSC_H3K27AC.peak.txt.gz |
| `chain9` | https://hgdownload.soe.ucsc.edu/goldenPath/mm10/liftOver/mm10ToMm9.over.chain.gz |
| `m_external` | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE42nnn/GSE42207/suppl/GSE42207_RAW.tar |

## Thresholds and gates

The literal thresholds, the primary statistic (50 kb window, conditional hypergeometric model stratified by
opportunity bins, nonrepeat activity and expression), the fixed comparisons of section 4.3 and the gate table of
section 6 (G0 to G8) are those of the work order at the digest above and are not restated here, so that no
transcription can alter them. The direct matched contrast R(ERV) minus R(nonrepeat) is the decision statistic for
ERV specificity (section 4.5). No threshold will be changed after results are seen.

## Agent analyses, in the order in which they will be attempted

Seeds: 260616 (2,000-draw component bootstrap, as in the work order), 20261216 (10,000-draw paired bootstrap and
all new simulations), 9,999 circular shifts for the spatial null.

1. Core program, then the first Python block of section 8 (independent numerical audit), then the version 1.1
   block (control resolution, alternate conditioning, recurrent preference, localized outcome).
2. Section 5A: independent recomputation of the primary count and expectation from the TSVs; attrition table;
   deterministic audit of 100 records per species; merged-fragment and interval-overlap sensitivity.
3. Section 5B: linked-component bootstrap; chromosome-respecting circular-shift null of mouse residuals;
   simulation of independent-null, correlated-background and odds-ratio-2 data at the observed margins, with the
   work order's criteria for an unreliable procedure (rejection above 7.5% or coverage below 90%).
4. Section 4.6: farther nonrepeat comparator (10 to 25 kb) with the stated calipers; annulus background
   (50 to 100 kb); null with a shared regional effect; search for an untouched trophoblast cohort.
5. Section 5A.4 covariates (GC, mappability, blacklist, gene density, repeat length and divergence) where the
   inputs can be retrieved; standardized differences above 0.1 trigger the adjusted model.
6. Section 5C: ancestry states from chain alignments for every eligible locus, blind to marks, with unknown never
   converted to absence; parsimony histories with gain costs 1, 2 and 5.
7. Section 5D (contact data) only if a suitable Hi-C matrix can be verified; otherwise recorded as unavailable.
8. Literature audit (four fixed queries), gates G0 to G8, claim ledger, figures, manuscript, exact rerun on the
   verified cache, offline empty-cache failure test, critical review.

If time or inputs run short, items are dropped from the bottom of this list upward, never the reporting stage,
and each dropped item receives a recorded disposition.
