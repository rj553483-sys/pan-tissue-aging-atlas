# Pan-Tissue Aging Atlas v10.1: Empirical Random-Effects Cross-Tissue Meta-Analysis, Pathway Enrichment, and Methodological Audit

Author: Jacob J. Rasmussen — Independent Researcher, Wisconsin, USA  
ORCID: 0009-0009-7084-6523  
Zenodo Version DOI (v10.1): https://doi.org/10.5281/zenodo.25618325 (prior v10.0 archive: https://doi.org/10.5281/zenodo.25610752)  
Zenodo Concept DOI (all versions): https://doi.org/10.5281/zenodo.25610751  
Release Date: December 24, 2026 (America/Chicago, UTC-6)  
Supersedes: Pan-Tissue Aging Atlas v10.0 (retains locked 31-cohort DerSimonian–Laird meta-analysis unchanged; adds independently audited v10.1 pathway enrichment, I² heterogeneity power audit, independence-null permutation & VIF sensitivity checks, and LOCO/cross-platform concordance)  
Primary Artifacts & Provenance:  
• Reproducible meta-analysis script: scripts/run_v10_meta_analysis.py  
• Full 22,746-gene random-effects table: results/pan_tissue_v10_meta_analysis.csv (SHA-256: e4dc141bbda1f2c60b7d2f89e48ce167c7ad56684b46243e3be2e6c1a19cbad7)  
• Sex-locus-purged consensus panel (698 genes, SRY removed): bio/validated_pc1.txt (SHA-256: 00a26b1960ce011b13cbe81f4b4f888dc9181dad17679923d5b3ff7f531443e0)

# Abstract & v10.1 Ground-Truth Release Summary

Pan-Tissue Aging Atlas v10.1 builds directly upon the locked v10.0 deterministic DerSimonian–Laird (1986) random-effects cross-tissue meta-analysis across 31 clean, de-confounded human transcriptomic cohorts encompassing 6,694 independent human samples (derived from 6,818 primary profiles across 17 verified NCBI GEO cohorts and 14 GTEx v8 tissues, with GSE52237 excluded for lacking deposited donor age, GSE11882 collapsed from 173 regional profiles to 57 unique donors to remove pseudoreplication, and GSE96750 restricted to 49 adult donors ≥18 years).

All quarantined and unverified legacy artifacts from v9.0–v9.1 have been permanently expelled and replaced with primary empirical outputs:  
• v10.1 Audited Pathway, Heterogeneity & Concordance Expansion (Section 3.3): Adds descriptive 698-gene panel ORA and two-sided competitive Mann–Whitney U rank enrichment across MSigDB Hallmark 2020, Reactome 2022, and GO Biological Process 2023 (bg = 22,746 genes; 4,997 sets), I² heterogeneity stratification with matched-draw coverage/annotation power analysis, 1,000-permutation independence-null controls paired with a cohort-level gene-correlation VIF sensitivity check, and 31-fold LOCO stability plus GEO (17 cohorts: 12 microarray, 5 RNA-seq) vs. GTEx v8 (RNA-seq, 14 tissues) cross-platform concordance (728/1,517 full-analysis significant sets concordant at q ≤ 0.05 with same sign in both arms).  
• Pillar 1 (Cohort & Sex-Locus De-Confounding): Retires the unverified legacy n = 740 / PC1 = 64.40% -\> 15.29% claim and purges SRY plus 15 Y-chromosome and X-inactivation loci (RPS4Y1, DDX3Y, UTY, KDM5D, EIF1AY, ZFY, USP9Y, TMSB4Y, NLGN4Y, PRKY, TXLNGY, TTTY14, TTTY15, XIST, TSIX) from bio/validated_pc1.txt.  
• Pillar 2 (True Random-Effects Pan-Tissue Consensus): Across 22,746 genes tested in k \>= 10 cohorts, 2,882 genes reach genome-wide random-effects significance (q_BH \<= 0.05; 1,203 at q_BH \<= 0.01; 416 at q_BH \<= 0.001), and 698 genes replicate concordantly across both GEO and GTEx v8 (k \>= 20, n_GEO \>= 8, n_GTEx \>= 10, p \< 0.05 in both platforms). The true pan-tissue signature recovers canonical mammalian aging biology — mitochondrial OXPHOS, TCA-cycle, and mitochondrial translation decline (ZNF518B, BDH1, OPA3, SLC25A23, FITM2, DLAT, MRPS33, TRMT10C, ATP5G3, ATP5J, MDH1, DLD) alongside canonical senescence, inflammatory, and ECM/TNF-receptor upregulation (EDA2R, RGS1, CP, CCN2/CTGF, CDKN1A, EFEMP1, FMO2, C5AR1, ATF3, CXCL10).  
• Explicit Expulsion of Legacy Quarantined Lists: Nine of the 10 flagged unsupported legacy genes (LINC00312, MIR6787, SLIT2, MCAM, CRIM1, PDZD2, EFNB2, RBP4, GREM1) fail pan-tissue random-effects FDR (q_BH \> 0.05) and are permanently expelled; only EEF1A2 reaches modest tissue-enriched significance (q_BH = 0.00635, outside the top 100).  
• Pillar 3 (Honest Deconvolution Scope & GTEx v8 Concordance): Explicitly scopes CIBERSORTx LM22 to 22 blood/hematopoietic leukocyte phenotypes only (deferring solid-tissue parenchymal deconvolution to Tabula Sapiens custom scRNA-seq signature matrices) and replaces the legacy '50/73 = 68.5%' claim with direct 14-tissue GTEx v8 (n = 6,091, SMRIN \>= 6.0, sex + SMTSISCH adjusted) cross-platform validation.  
• Pillar 4 (Retirement of Legacy LINCS L1000 Scores): Permanently expels the unverified v9.0/v9.1 single-agent LINCS scores (Rapamycin -0.7300 through Trametinib -0.4950) and multiplicative triple-combination claim (Fa = 0.96), replacing them with a prospective CLUE/LINCS L1000 connectivity framework anchored to the empirical 698-gene v10.0 signature.

# 1\. Pillar 1: De-Confounded Empirical Cohort Architecture & Statistical Design

## 1.1 Cohort Selection, Deduplication & Metadata Ground-Truth Filtering

Primary transcriptomic matrices were downloaded directly from NCBI GEO FTP and GTEx Portal v8 (GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz and sample/subject phenotype tables). Three mandatory de-confounding rules were enforced prior to meta-analysis:  
• Exclusion of GSE52237 (Small Airway Epithelium, n = 58, GPL570): Direct inspection of the deposited NCBI GEO series matrix confirmed only smoking status and cilia length are present; no donor age field is publicly deposited. GSE52237 is therefore excluded.  
• Elimination of Multi-Region Brain Pseudoreplication (GSE11882): GSE11882 profiles 173 samples across four brain regions from only 57 unique cognitively normal donors (and is the control subset of GSE48350, which is never combined). Meta-analysis uses the donor-averaged GSE11882_individual_level table (n = 57) so each donor contributes one independent observation.  
• Exclusion of Pediatric Development Confounding (GSE96750): The full GSE96750 heart left ventricle series (n = 57) includes pediatric/adolescent donors (\<18 years), confounding somatic development with adult aging. Meta-analysis uses the adult-only GSE96750_age_ge18 table (n = 49).

| Cohort | Source | Tissue | Design | n | Covariates (k) | df_resid | Genes |  
| --- | --- | --- | --- | --- | --- | --- | --- |  
| GSE106940 | GEO | Skin (dermis + epidermis) | binary | 20 | 1 | 17 | 21,753 |  
| GSE107037 | GEO | Liver | continuous | 33 | 1 | 30 | 21,753 |  
| GSE11882_individual_level | GEO | Brain (donor-averaged, 4 regions) | continuous | 57 | 1 | 54 | 21,753 |  
| GSE133815 | GEO | Liver | continuous | 23 | 1 | 20 | 21,753 |  
| GSE152738 | GEO | Liver | binary | 58 | 0 | 56 | 5,131 |  
| GSE165192 | GEO | Lung (distal, RNA-seq) | continuous | 85 | 0 | 83 | 23,928 |  
| GSE175495 | GEO | Adipose (subcutaneous, RNA-seq) | binary | 22 | 0 | 20 | 20,168 |  
| GSE18876 | GEO | Skin (non-sun-exposed, males) | continuous | 98 | 0 | 96 | 17,324 |  
| GSE214476 | GEO | Endothelial cells (RNA-seq) | binary | 12 | 0 | 10 | 17,994 |  
| GSE237029 | GEO | PBMC (males) | binary | 9 | 0 | 7 | 21,753 |  
| GSE263566 | GEO | Heart left ventricle (RNA-seq) | binary | 16 | 0 | 14 | 14,906 |  
| GSE293163 | GEO | PBMC (baseline, RNA-seq) | binary | 15 | 0 | 13 | 16,863 |  
| GSE32719 | GEO | Bone-marrow HSCs | continuous | 27 | 0 | 25 | 21,753 |  
| GSE38718 | GEO | Skeletal muscle | binary | 22 | 1 | 19 | 21,753 |  
| GSE53890 | GEO | Brain frontal cortex | continuous | 41 | 1 | 38 | 21,753 |  
| GSE67098 | GEO | Epidermis (dispase-separated) | continuous | 16 | 2 | 12 | 21,753 |  
| GSE96750_age_ge18 | GEO | Heart left ventricle (adults \>=18y) | continuous | 49 | 1 | 46 | 13,884 |  
| GTEx_v8_Adipose_Subcutaneous | GTEx | Adipose - Subcutaneous | continuous | 592 | 2 | 588 | 20,176 |  
| GTEx_v8_Artery_Aorta | GTEx | Artery - Aorta | continuous | 393 | 2 | 389 | 19,985 |  
| GTEx_v8_Artery_Tibial | GTEx | Artery - Tibial | continuous | 619 | 2 | 615 | 19,327 |  
| GTEx_v8_Brain_Cortex | GTEx | Brain - Cortex | continuous | 217 | 2 | 213 | 19,613 |  
| GTEx_v8_Brain_Frontal_Cortex_BA9 | GTEx | Brain - Frontal Cortex (BA9) | continuous | 186 | 2 | 182 | 19,541 |  
| GTEx_v8_Brain_Hippocampus | GTEx | Brain - Hippocampus | continuous | 164 | 2 | 160 | 19,100 |  
| GTEx_v8_Heart_Left_Ventricle | GTEx | Heart - Left Ventricle | continuous | 369 | 2 | 365 | 15,874 |  
| GTEx_v8_Kidney_Cortex | GTEx | Kidney - Cortex | continuous | 53 | 2 | 49 | 19,898 |  
| GTEx_v8_Liver | GTEx | Liver | continuous | 193 | 2 | 189 | 16,828 |  
| GTEx_v8_Lung | GTEx | Lung | continuous | 528 | 2 | 524 | 22,018 |  
| GTEx_v8_Muscle_Skeletal | GTEx | Muscle - Skeletal | continuous | 796 | 2 | 792 | 15,864 |  
| GTEx_v8_Skin_Not_Sun_Exposed_Suprapubic | GTEx | Skin - Not Sun Exposed (Suprapubic) | continuous | 568 | 2 | 564 | 20,561 |  
| GTEx_v8_Skin_Sun_Exposed_Lower_leg | GTEx | Skin - Sun Exposed (Lower leg) | continuous | 667 | 2 | 663 | 20,603 |  
| GTEx_v8_Whole_Blood | GTEx | Whole Blood | continuous | 746 | 2 | 742 | 15,506 |

Total clean meta-analysis sample size: 6,694 de-confounded independent human samples across 31 cohorts (17 GEO cohorts, n = 603; 14 GTEx v8 tissues, n = 6,091; derived from 6,818 primary profiles audited).

## 1.2 DerSimonian–Laird Random-Effects Meta-Analysis Formulation

Upstream cohort preprocessing follows standard empirical-Bayes moderated linear modeling for microarrays (limma; Ritchie et al. 2015) and negative-binomial generalized linear modeling for raw RNA-seq counts (DESeq2; Love et al. 2014), with within-cohort age effects standardized on a common scale prior to cross-study synthesis.

Because the 31 cohorts span mixed experimental designs (22 continuous-age regression cohorts and 9 binary old-vs-young contrast cohorts) and mixed platforms (Affymetrix microarrays and Illumina RNA-seq), raw regression slopes are on incommensurable scales across binary vs. continuous studies. We therefore employ a two-tier random-effects framework:

1\. Primary 31-Cohort Scale-Free Estimator (Fisher's z of Partial Correlation): For each gene in cohort i with sample size n_i, covariate count k_cov,i, and residual degrees of freedom df_i = n_i - 2 - k_cov,i, the OLS age t-statistic is converted to its exact partial correlation r_i = t_i / sqrt(t_i^2 + df_i) and Fisher's z-transform z_i = atanh(r_i) with exact sampling variance v_i = 1 / (df_i - 1). For every gene measured in k \>= 10 cohorts (N = 22,746 genes), we compute fixed-effect weights w_i = 1/v_i, Cochran's heterogeneity Q = sum(w_i  (z_i - theta_FE)^2), Higgins' I^2 = max(0, (Q - (k - 1))/Q)  100%, DerSimonian–Laird between-study variance tau^2 = max(0, (Q - (k - 1))/C), random-effects weights w_i = 1 / (v_i + tau^2), pooled effect theta_RE = sum(w_i z_i) / sum(w_i), SE_RE = 1 / sqrt(sum(w_i)), pooled partial correlation r_RE = tanh(theta_RE), meta-Z = theta_RE / SE_RE, two-sided p_meta, and Benjamini–Hochberg q_BH.  
2\. Secondary 22-Cohort Continuous-Age Slope Estimator: Across the 22 continuous-age cohorts (8 continuous GEO + 14 GTEx v8), we run an independent DerSimonian–Laird random-effects model directly on age_slope_per_decade (log2 expression change per decade, v_i = |slope_i / t_i|^2) to provide physically interpretable decadal effect sizes alongside scale-free r_RE.

## 1.3 Sex-Locus Purging & Rebuilt bio/validated_pc1.txt

In v9.1, audit inspection revealed SRY remained unpurged in bio/validated_pc1.txt alongside legacy unverified PC1 variance claims (64.40% -\> 15.29% on n = 740). In v10.0, those legacy PC1 figures are retired, and bio/validated_pc1.txt is deterministically regenerated from the 31-cohort meta-analysis after explicitly purging SRY and 15 additional Y-chromosome / X-inactivation loci (RPS4Y1, DDX3Y, UTY, KDM5D, EIF1AY, ZFY, USP9Y, TMSB4Y, NLGN4Y, PRKY, TXLNGY, TTTY14, TTTY15, XIST, TSIX). The purged file contains 698 cross-platform validated genes (q_BH \<= 0.05, k \>= 20, n_GEO \>= 8, n_GTEx \>= 10, concordant direction with p \< 0.05 in both GEO and GTEx v8; verified SRY count = 0).

# 2\. Pillar 2: Empirical Pan-Tissue Aging Consensus & Legacy Expulsion Audit

## 2.1 Top 15 Unconstrained Pan-Tissue Random-Effects Genes (k \>= 10)

| Rank | Gene | k (GEO/GTEx) | Dir | r_RE | meta-Z | q_BH | Q | I² (%) | Sig (q≤.05) | Slope (log2/dec) |  
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |  
| 1 | ZNF518B | 29 (15/14) | down | -0.2786 | -9.11 | 1.82e-15 | 116.9 | 76.0% | 14 (0↑/14↓) | -0.0644 |  
| 2 | PFN1P2 | 12 (1/11) | up | +0.1234 | +8.63 | 7.11e-14 | 9.9 | 0.0% | 6 (6↑/0↓) | +0.0434 |  
| 3 | RP11-817I4.1 | 13 (3/10) | up | +0.1248 | +7.98 | 1.10e-11 | 8.9 | 0.0% | 5 (5↑/0↓) | +0.0423 |  
| 4 | RP11-20I20.4 | 16 (2/14) | up | +0.1135 | +7.82 | 2.91e-11 | 18.2 | 17.4% | 8 (8↑/0↓) | +0.0746 |  
| 5 | RP11-950C14.7 | 10 (1/9) | up | +0.1145 | +7.64 | 9.71e-11 | 7.4 | 0.0% | 5 (5↑/0↓) | +0.0490 |  
| 6 | RGS1 | 30 (16/14) | up | +0.1742 | +7.62 | 9.82e-11 | 67.8 | 57.3% | 10 (10↑/0↓) | +0.1309 |  
| 7 | TRIM73 | 13 (4/9) | up | +0.1487 | +7.53 | 1.50e-10 | 15.8 | 24.3% | 5 (5↑/0↓) | +0.0407 |  
| 8 | ZDHHC4 | 30 (16/14) | down | -0.1458 | -7.53 | 1.50e-10 | 49.7 | 41.6% | 11 (0↑/11↓) | -0.0313 |  
| 9 | RP11-403A3.2 | 10 (1/9) | up | +0.1591 | +7.43 | 2.79e-10 | 11.9 | 24.4% | 4 (4↑/0↓) | +0.1052 |  
| 10 | AC000120.7 | 11 (4/7) | up | +0.1329 | +7.30 | 6.30e-10 | 11.0 | 8.9% | 5 (5↑/0↓) | +0.0473 |  
| 11 | XXBAC-BPGBPG55C20.1 | 11 (1/10) | up | +0.1164 | +7.28 | 6.30e-10 | 10.3 | 2.5% | 5 (5↑/0↓) | +0.0556 |  
| 12 | EDA2R | 26 (14/12) | up | +0.2614 | +7.28 | 6.30e-10 | 125.0 | 80.0% | 12 (11↑/1↓) | +0.1067 |  
| 13 | BDH1 | 30 (16/14) | down | -0.1224 | -7.11 | 2.10e-9 | 41.7 | 30.4% | 8 (0↑/8↓) | -0.0438 |  
| 14 | NKAPL | 26 (13/13) | down | -0.1315 | -7.07 | 2.58e-9 | 36.3 | 31.1% | 6 (0↑/6↓) | -0.0373 |  
| 15 | RP11-150O12.6 | 11 (2/9) | up | +0.1146 | +7.04 | 2.89e-9 | 11.3 | 11.3% | 4 (4↑/0↓) | +0.0463 |

Critical Methodological Audit Note (Platform-Asymmetry Artifact): Inspecting Table 2.1 reveals a subtle artifact that naive pipelines miss: 8 of the top 15 unconstrained k \>= 10 hits (PFN1P2, RP11-817I4.1, RP11-20I20.4, RP11-950C14.7, RP11-403A3.2, AC000120.7, XXBAC-BPGBPG55C20.1, RP11-150O12.6) are GENCODE-annotated pseudogenes or uncharacterized lincRNAs assayed almost exclusively in GTEx v8 RNA-seq (1–4 GEO cohorts vs. 7–14 GTEx tissues). Because they are largely absent from Affymetrix GPL570 microarrays, their inter-study heterogeneity I² is artificially depressed (0.0%–24.4%) by single-platform homogeneity. To isolate true cross-platform pan-tissue biological drivers, Table 2.2 enforces balanced cross-platform replication (k \>= 20, n_GEO \>= 8, n_GTEx \>= 10, concordant sign with p \< 0.05 in both GEO and GTEx v8).

## 2.2 Top 15 Cross-Platform Validated Pan-Tissue Aging Consensus Genes

| Rank | Gene | k (GEO/GTEx) | Dir | r_RE | meta-Z | GEO Z | GTEx Z | q_BH | I² (%) | Slope (log2/dec) |  
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |  
| 1 | ZNF518B | 29 (15/14) | down | -0.2786 | -9.11 | -5.67 | -7.52 | 1.82e-15 | 76.0% | -0.0644 |  
| 2 | RGS1 | 30 (16/14) | up | +0.1742 | +7.62 | +3.44 | +7.76 | 9.82e-11 | 57.3% | +0.1309 |  
| 3 | ZDHHC4 | 30 (16/14) | down | -0.1458 | -7.53 | -1.98 | -7.44 | 1.50e-10 | 41.6% | -0.0313 |  
| 4 | EDA2R | 26 (14/12) | up | +0.2614 | +7.28 | +1.96 | +8.44 | 6.30e-10 | 80.0% | +0.1067 |  
| 5 | BDH1 | 30 (16/14) | down | -0.1224 | -7.11 | -3.94 | -6.75 | 2.10e-9 | 30.4% | -0.0438 |  
| 6 | FMO3 | 28 (15/13) | up | +0.1799 | +6.88 | +2.49 | +8.40 | 7.24e-9 | 63.4% | +0.0615 |  
| 7 | CP | 27 (14/13) | up | +0.2095 | +6.84 | +2.92 | +6.81 | 9.20e-9 | 73.6% | +0.1182 |  
| 8 | SOCS7 | 29 (15/14) | down | -0.1809 | -6.62 | -4.35 | -5.32 | 3.72e-8 | 68.5% | -0.0434 |  
| 9 | OPA3 | 30 (16/14) | down | -0.1345 | -6.54 | -2.60 | -7.11 | 5.90e-8 | 46.9% | -0.0271 |  
| 10 | NEFH | 23 (13/10) | down | -0.1663 | -6.43 | -2.66 | -5.88 | 1.04e-7 | 49.6% | -0.0439 |  
| 11 | PCDHB7 | 26 (15/11) | up | +0.1336 | +6.20 | +3.97 | +4.49 | 4.05e-7 | 36.3% | +0.0314 |  
| 12 | SLC25A23 | 30 (16/14) | down | -0.1739 | -6.06 | -2.43 | -5.85 | 7.95e-7 | 72.2% | -0.0517 |  
| 13 | PCDHB16 | 27 (15/12) | up | +0.1737 | +6.06 | +3.33 | +4.93 | 7.95e-7 | 67.2% | +0.0506 |  
| 14 | WSB2 | 31 (17/14) | down | -0.1859 | -6.06 | -2.04 | -6.58 | 7.95e-7 | 76.3% | -0.0577 |  
| 15 | CENPBD1 | 27 (13/14) | down | -0.1602 | -6.02 | -2.13 | -6.30 | 9.36e-7 | 68.1% | -0.0456 |

Biological Interpretation: The cross-platform validated apex directly recapitulates canonical human aging biology across independent studies:  
• ZNF518B (Z = -9.11, q_BH = 1.82e-15, GEO Z = -5.67, GTEx Z = -7.52) is the #1 pan-tissue declining gene overall and cross-platform, encoding a G9a/GLP H3K9-methyltransferase-interacting zinc finger protein tied to chromatin maintenance.  
• EDA2R (Z = +7.28, q_BH = 6.30e-10, r_RE = +0.2614, +0.1067 log2/decade) is a p53-inducible TNF-receptor superfamily member widely recognized in GTEx and cross-tissue aging meta-analyses (Yang et al., 2015; Shokhirev & Johnson, 2021) as one of the strongest conserved human aging biomarkers.  
• BDH1 (Z = -7.11, I² = 30.4%), OPA3 (Z = -6.54, I² = 46.9%), and SLC25A23 (Z = -6.06) reflect conserved mitochondrial bioenergetic and Ca2+-transport decline, while RGS1 (Z = +7.62), CP (ceruloplasmin, Z = +6.84), FMO3 (Z = +6.88), and protocadherins (PCDHB7, PCDHB16) capture immune/acute-phase and cell-adhesion remodeling.

## 2.3 Canonical Mitochondrial OXPHOS/TCA Consensus & Replicated Prior-Literature Candidates

The empirical v10.0 consensus aligns with prior multi-cohort human and mammalian aging transcriptomes, including peripheral blood meta-analysis (Peters et al. 2015), cross-tissue mammalian meta-analysis (Palmer et al. 2021), and curated human aging-gene catalogs in GenAge/HAGR (Tacutu et al. 2018).

| Gene | Category | k (GEO/GTEx) | Dir | r_RE | meta-Z | q_BH | I² (%) | Sig (↑/↓) | Slope (log2/dec) |  
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |  
| ZNF518B | Mitochondrial / OXPHOS-TCA | 29 (15/14) | down | -0.2786 | -9.11 | 1.82e-15 | 76.0% | 14 (0↑/14↓) | -0.0644 |  
| FITM2 | Mitochondrial / OXPHOS-TCA | 29 (15/14) | down | -0.1363 | -5.46 | 1.03e-5 | 62.7% | 13 (0↑/13↓) | -0.0304 |  
| DLAT | Mitochondrial / OXPHOS-TCA | 31 (17/14) | down | -0.1640 | -5.42 | 1.18e-5 | 75.4% | 12 (0↑/12↓) | -0.0472 |  
| MRPS33 | Mitochondrial / OXPHOS-TCA | 30 (16/14) | down | -0.1412 | -4.98 | 8.07e-5 | 71.3% | 11 (0↑/11↓) | -0.0340 |  
| TRMT10C | Mitochondrial / OXPHOS-TCA | 28 (14/14) | down | -0.1588 | -4.37 | 7.64e-4 | 82.7% | 13 (2↑/11↓) | -0.0526 |  
| ATP5G3 | Mitochondrial / OXPHOS-TCA | 29 (15/14) | down | -0.1277 | -4.25 | 0.0011 | 74.9% | 12 (1↑/11↓) | -0.0377 |  
| COPS5 | Mitochondrial / OXPHOS-TCA | 30 (16/14) | down | -0.1543 | -4.22 | 0.0012 | 83.6% | 13 (2↑/11↓) | -0.0317 |  
| ATP5J | Mitochondrial / OXPHOS-TCA | 29 (15/14) | down | -0.1368 | -3.96 | 0.0026 | 81.5% | 11 (1↑/10↓) | -0.0346 |  
| MDH1 | Mitochondrial / OXPHOS-TCA | 30 (16/14) | down | -0.1274 | -3.90 | 0.0031 | 78.8% | 12 (1↑/11↓) | -0.0406 |  
| DLD | Mitochondrial / OXPHOS-TCA | 30 (16/14) | down | -0.1318 | -3.80 | 0.0041 | 81.4% | 13 (1↑/12↓) | -0.0378 |  
| LCAT | Lipid / Acute-Phase | 31 (17/14) | up | +0.1218 | +3.67 | 0.0059 | 79.8% | 12 (11↑/1↓) | +0.0407 |  
| SLC25A40 | Mitochondrial (NS: high I²) | 30 (16/14) | down | -0.0917 | -2.38 | 0.0945 | 85.4% | 14 (3↑/11↓) | -0.0247 |  
| CCN2 | Replicated Prior-Lit Candidate | 30 (16/14) | up | +0.1353 | +5.25 | 2.59e-5 | 65.9% | 7 (7↑/0↓) | +0.0919 |  
| CDKN1A | Replicated Prior-Lit Candidate | 31 (17/14) | up | +0.1319 | +5.20 | 3.22e-5 | 64.2% | 7 (7↑/0↓) | +0.0598 |  
| FMO2 | Replicated Prior-Lit Candidate | 27 (14/13) | up | +0.0969 | +4.96 | 8.70e-5 | 36.5% | 4 (4↑/0↓) | +0.0426 |  
| EFEMP1 | Replicated Prior-Lit Candidate | 30 (16/14) | up | +0.1176 | +4.42 | 6.51e-4 | 67.8% | 8 (8↑/0↓) | +0.0500 |  
| C5AR1 | Replicated Prior-Lit Candidate | 29 (15/14) | up | +0.1030 | +3.26 | 0.0167 | 77.5% | 5 (5↑/0↓) | +0.0505 |  
| HMGA1 | Replicated Prior-Lit Candidate | 30 (16/14) | down | -0.0975 | -3.21 | 0.0190 | 75.1% | 9 (2↑/7↓) | -0.0287 |  
| ACO1 | Replicated Prior-Lit Candidate | 30 (16/14) | down | -0.0700 | -3.05 | 0.0267 | 56.0% | 4 (0↑/4↓) | -0.0222 |  
| ATF3 | Replicated Prior-Lit Candidate | 31 (17/14) | up | +0.0703 | +2.95 | 0.0322 | 59.1% | 6 (6↑/0↓) | +0.0384 |  
| TGFBR3 | Replicated Prior-Lit Candidate | 31 (17/14) | up | +0.0755 | +2.87 | 0.0382 | 66.5% | 8 (6↑/2↓) | +0.0312 |  
| CXCL10 | Replicated Prior-Lit Candidate | 31 (17/14) | up | +0.0687 | +2.76 | 0.0470 | 62.5% | 5 (5↑/0↓) | +0.0482 |

Why Random-Effects Beats Vote-Counting (SLC25A40 Case Study): Under naive cohort vote-counting, SLC25A40 reached q \<= 0.05 in 14/31 cohorts (11↓, 3↑). Under DerSimonian–Laird random-effects pooling, however, those 3 strongly opposing upregulated tissues inflate between-study heterogeneity to I² = 85.4%, widening SE_RE and pulling SLC25A40 to Z = -2.38, q_BH = 0.0945 (non-significant). Conversely, canonical TCA-cycle/OXPHOS genes (FITM2, DLAT, MRPS33, TRMT10C, ATP5G3, ATP5J, MDH1, DLD) and prior-literature senescence/ECM/inflammatory markers (CCN2/CTGF, CDKN1A, FMO2, EFEMP1, C5AR1, HMGA1, ACO1, ATF3, TGFBR3, CXCL10) survive strict random-effects BH-FDR cleanly.

## 2.4 Transparent Post-Mortem Audit: Why the 10 Flagged Legacy Genes Failed Replication

In v9.1, 25 legacy consensus genes (tru_master) were quarantined and 10 loci lacking prior literature support were flagged. Table 2.4 documents the exact empirical random-effects outcome for all 10 flagged loci, justifying their permanent expulsion from the Atlas consensus:

| Legacy Gene | k (GEO/GTEx) | Pooled Dir | meta-Z | q_BH | I² (%) | Cohort Sig (↑/↓) | v10.0 Verdict & Failure Mechanism |  
| --- | --- | --- | --- | --- | --- | --- | --- |  
| CRIM1 | 31 (17/14) | up | +1.26 | 0.4303 | 61.1% | 2 (2↑/0↓) | EXPELLED — 0/17 GEO cohorts significant; weak tissue-restricted GTEx signal (2/14), NS overall (q_BH = 0.430). |  
| EEF1A2 | 28 (14/14) | down | -3.64 | 0.0064 | 65.7% | 5 (0↑/5↓) | DEMOTED (not pan-tissue consensus) — Sole survivor among 10 (q_BH = 0.00635, 5/28 down); neuron/muscle-enriched, outside top 100\. |  
| EFNB2 | 30 (17/13) | down | -2.33 | 0.1031 | 80.1% | 6 (1↑/5↓) | EXPELLED — High cross-tissue heterogeneity (I² = 80.1%, mixed direction 1↑/5↓), fails BH-FDR (q_BH = 0.103). |  
| GREM1 | 23 (13/10) | up | +2.46 | 0.0816 | 41.7% | 2 (2↑/0↓) | EXPELLED — 0/13 GEO cohorts significant; only 2/10 GTEx tissues significant, fails BH-FDR (q_BH = 0.0816). |  
| LINC00312 | 11 (11/0) | down | -0.42 | 0.8337 | 12.9% | 0 (0↑/0↓) | EXPELLED — Complete non-replication (0/11 GEO sig; absent in all 14 GTEx tissues above TPM filter). |  
| MCAM | 30 (16/14) | up | +1.13 | 0.4920 | 79.0% | 4 (2↑/2↓) | EXPELLED — 50/50 directional split (2↑ vs 2↓; I² = 79.0%, Z = +1.13, q_BH = 0.492). |  
| MIR6787 | 11 (9/2) | up | +2.10 | 0.1494 | 67.0% | 1 (1↑/0↓) | EXPELLED — MicroRNA absent in 12/14 GTEx tissues; 1/11 cohort sig, NS under random-effects. |  
| PDZD2 | 27 (15/12) | down | -1.52 | 0.3242 | 81.0% | 4 (0↑/4↓) | EXPELLED — High cross-tissue heterogeneity (I² = 81.0%, Z = -1.52, q_BH = 0.324). |  
| RBP4 | 29 (15/14) | down | -2.33 | 0.1029 | 78.7% | 9 (2↑/7↓) | EXPELLED — Driven by tissue-specific GTEx effects with mixed directions (2↑/7↓, I² = 78.7%), fails BH-FDR (q_BH = 0.103). |  
| SLIT2 | 29 (16/13) | down | -0.34 | 0.8713 | 83.7% | 9 (3↑/6↓) | EXPELLED — Severe cross-tissue directional opposition (3↑ vs 6↓; I² = 83.7%, Z = -0.34, q_BH = 0.871). |

# 3\. Pillar 3: Honest Deconvolution Scope & GTEx v8 Cross-Platform Concordance

## 3.1 CIBERSORTx LM22 Scope Boundary & Tabula Sapiens Roadmap

Bulk tissue differential expression reflects a composite of cell-intrinsic transcriptional drift and age-associated shifts in tissue cellular composition (e.g., leukocyte infiltration, adipocyte/fibroblast remodeling, parenchymal attrition).  
• What LM22 Can and Cannot Do: The CIBERSORTx LM22 signature matrix (Newman et al., 2019, doi:10.1038/s41587-019-0114-2) resolves 22 human blood/hematopoietic immune cell phenotypes only. It is appropriate for controlling leukocyte composition in peripheral blood (Whole_Blood, GSE237029, GSE293163) and for estimating infiltrating immune fractions in solid organs, but it cannot deconvolve non-hematopoietic parenchymal or stromal cell proportions (neurons/astrocytes/oligodendrocytes in brain, hepatocytes/stellate cells in liver, cardiomyocytes/fibroblasts in heart, myofibers in skeletal muscle).  
• Expulsion of Legacy Claim: The unverified v9.0/v9.1 claim of '73 empirical drivers, 50 replicated in GTEx v8 (68.5%)' is retired.  
• Solid-Tissue Deconvolution Roadmap (Phase 3): Establishing parenchymal cell-intrinsic aging drift in solid organs requires constructing tissue-matched single-cell reference signature matrices from The Tabula Sapiens human multi-organ scRNA-seq atlas (Tabula Sapiens Consortium, 2022, doi:10.1126/science.abl4896, PMID 35549404) and applying CIBERSORTx High-Resolution / MuSiC deconvolution prior to residualizing cell-type fractions.

## 3.2 Executed GTEx v8 Cross-Platform Concordance (14 Tissues, n = 6,091)

Across 14 Atlas-matched GTEx v8 tissues (SMRIN \>= 6.0, where SMRIN = RNA Integrity Number, controlling for biological sex and SMTSISCH = postmortem ischemic time in minutes; n = 6,091 samples), independent GTEx-only vs. GEO-only random-effects pooling confirms 698 genes with concordant directional sign and p \< 0.05 in both platforms (q_BH \<= 0.05 overall). High-sample GTEx tissues (Muscle_Skeletal n=796, Whole_Blood n=746, Skin_Sun_Exposed n=667, Artery_Tibial n=619, Adipose_Subcutaneous n=592) provide deep statistical power, while smaller tissues (Kidney_Cortex n=53, Liver n=193) remain power-limited and exhibit higher sampling variance appropriately down-weighted by inverse-variance random-effects pooling.


## 3.3 Pathway Enrichment, Heterogeneity Sensitivity & Cross-Platform Concordance (v10.1 Verified Expansion)

To test whether the locked v10.0 gene-level meta-analysis (22,746 tested genes at k ≥ 10; 2,882 at BH q ≤ 0.05; 698-gene consensus panel) organizes into coherent biological pathways—and to evaluate heterogeneity, null calibration, gene–gene correlation, and stability—we executed an independently audited downstream enrichment suite across three Enrichr gene-set snapshots: **MSigDB Hallmark 2020** (50/50 sets tested), **Reactome 2022** (1,414/1,818 sets tested), and **GO Biological Process 2023** (3,533/5,407 sets tested; 4,997 sets total within the 10–500 background-gene window). All 22,746 tested genes form the background universe (14,164 / 22,746 = 62.3% map to at least one tested set). Benjamini–Hochberg (BH) FDR control is applied within each library and query/stratum. All results were independently recomputed from locked inputs with zero arithmetic discrepancies (ORA p/q max relative diff ≤ 3.5e-15; rank MWU z/q max abs diff ≤ 4.4e-15).

### 3.3.1 Descriptive ORA of the 698-Gene Panel & Competitive Mann–Whitney U Rank Enrichment

Two complementary enrichment methods were run: (1) **one-sided hypergeometric over-representation analysis (ORA)** of the 698-gene panel split by direction (206 up, 492 down), which is **strictly descriptive** because the 698-gene panel was pre-selected on significance (q ≤ 0.05), cohort coverage (k ≥ 20), and cross-platform concordance; and (2) **two-sided competitive Mann–Whitney U (MWU) rank-sum enrichment** of set members versus non-members on the full 31-cohort DerSimonian–Laird `meta_z` (tie-corrected normal approximation; explicitly a competitive MWU test, not weighted running-sum GSEA).

Under descriptive ORA (BH q ≤ 0.05), `panel698_up` (K = 206) enriches 18 Hallmark, 6 Reactome, and 61 GO BP sets, while `panel698_down` (K = 492) enriches 6 Hallmark, 88 Reactome, and 51 GO BP sets. Under competitive MWU rank enrichment on `meta_z`, 33/50 Hallmark (17 up, 16 down), 542/1,414 Reactome (84 up, 458 down), and 942/3,533 GO BP (436 up, 506 down) sets reach BH q ≤ 0.05 under the independence assumption. All tables below are **strictly sorted by p-value** with zero selective ordering.

**Table 3.1. Strictly p-sorted descriptive ORA top hits for the 698-gene consensus panel (BH q ≤ 0.05; descriptive only due to panel selection circularity).**

| Direction | Library | Rank | Term | Overlap k / Set | Fold | p | BH q |
|---|---|---:|---|---:|---:|---:|---:|
| Up (K=206) | Hallmark | 1 | Interferon Gamma Response | 27/198 | 15.06 | 4.667e-24 | 2.334e-22 |
| Up (K=206) | Hallmark | 2 | Interferon Alpha Response | 11/95 | 12.79 | 1.034e-09 | 2.585e-08 |
| Up (K=206) | Hallmark | 3 | Allograft Rejection | 14/195 | 7.93 | 3.114e-09 | 4.741e-08 |
| Up (K=206) | Hallmark | 4 | KRAS Signaling Up | 14/198 | 7.81 | 3.793e-09 | 4.741e-08 |
| Up (K=206) | Hallmark | 5 | Epithelial Mesenchymal Transition | 13/199 | 7.21 | 3.563e-08 | 2.701e-07 |
| Up (K=206) | Hallmark | 6 | Complement | 13/200 | 7.18 | 3.781e-08 | 2.701e-07 |
| Up (K=206) | Hallmark | 7 | Inflammatory Response | 13/200 | 7.18 | 3.781e-08 | 2.701e-07 |
| Up (K=206) | Reactome | 1 | Regulation Of Complement Cascade (R-HSA-977606) | 7/45 | 17.18 | 1.530e-07 | 1.157e-04 |
| Up (K=206) | Reactome | 2 | Molecules Associated With Elastic Fibres (R-HSA-2129379) | 6/28 | 23.66 | 1.637e-07 | 1.157e-04 |
| Up (K=206) | Reactome | 3 | Complement Cascade (R-HSA-166658) | 7/55 | 14.05 | 6.336e-07 | 2.986e-04 |
| Up (K=206) | Reactome | 4 | Interferon Gamma Signaling (R-HSA-877300) | 8/86 | 10.27 | 1.145e-06 | 3.689e-04 |
| Up (K=206) | GO BP | 1 | Response To Cytokine (GO:0034097) | 10/122 | 9.05 | 1.704e-07 | 2.438e-04 |
| Up (K=206) | GO BP | 2 | Inflammatory Response (GO:0006954) | 13/230 | 6.24 | 1.935e-07 | 2.438e-04 |
| Up (K=206) | GO BP | 3 | Regulation Of Angiogenesis (GO:0045765) | 12/196 | 6.76 | 2.450e-07 | 2.438e-04 |
| Up (K=206) | GO BP | 4 | Response To Type II Interferon (GO:0034341) | 8/74 | 11.94 | 3.567e-07 | 2.438e-04 |
| Down (K=492) | Hallmark | 1 | Oxidative Phosphorylation | 47/185 | 11.75 | 9.568e-37 | 4.784e-35 |
| Down (K=492) | Hallmark | 2 | Myc Targets V1 | 22/196 | 5.19 | 3.207e-10 | 8.016e-09 |
| Down (K=492) | Hallmark | 3 | Adipogenesis | 20/194 | 4.77 | 9.035e-09 | 1.506e-07 |
| Down (K=492) | Reactome | 1 | Mitochondrial Translation (R-HSA-5368287) | 33/88 | 17.34 | 2.202e-32 | 1.996e-29 |
| Down (K=492) | Reactome | 2 | Mitochondrial Translation Elongation (R-HSA-5389840) | 32/82 | 18.04 | 4.234e-32 | 1.996e-29 |
| Down (K=492) | Reactome | 3 | Mitochondrial Translation Initiation (R-HSA-5368286) | 32/82 | 18.04 | 4.234e-32 | 1.996e-29 |
| Down (K=492) | Reactome | 4 | Mitochondrial Translation Termination (R-HSA-5419276) | 31/82 | 17.48 | 1.282e-30 | 4.531e-28 |
| Down (K=492) | Reactome | 5 | Translation (R-HSA-72766) | 47/262 | 8.29 | 2.020e-29 | 5.711e-27 |
| Down (K=492) | Reactome | 6 | Citric Acid (TCA) Cycle And Respiratory Electron Transport (R-HSA-1428517) | 34/147 | 10.69 | 2.199e-25 | 5.183e-23 |
| Down (K=492) | GO BP | 1 | Mitochondrial Translation (GO:0032543) | 29/97 | 13.82 | 2.589e-25 | 9.146e-22 |
| Down (K=492) | GO BP | 2 | Mitochondrial Gene Expression (GO:0140053) | 29/102 | 13.14 | 1.299e-24 | 2.295e-21 |

**Table 3.2. Strictly p-sorted top competitive Mann–Whitney U rank enrichment hits on 31-cohort DerSimonian–Laird `meta_z` (BH q assumes gene independence; see Section 3.3.3 for VIF sensitivity).**

| Direction | Library | Rank | Term | n | Rank z | AUC | p | BH q |
|---|---|---:|---|---:|---:|---:|---:|---:|
| Up (z > 0) | Hallmark | 1 | Interferon Gamma Response | 198 | +13.884 | 0.786 | 7.964e-44 | 1.991e-42 |
| Up (z > 0) | Hallmark | 2 | TNF-alpha Signaling via NF-kB | 199 | +12.695 | 0.761 | 6.269e-37 | 1.045e-35 |
| Up (z > 0) | Hallmark | 3 | Inflammatory Response | 200 | +10.804 | 0.722 | 3.288e-27 | 3.288e-26 |
| Up (z > 0) | Hallmark | 4 | Interferon Alpha Response | 95 | +10.146 | 0.801 | 3.465e-24 | 2.652e-23 |
| Up (z > 0) | Hallmark | 5 | Allograft Rejection | 195 | +10.139 | 0.711 | 3.712e-24 | 2.652e-23 |
| Up (z > 0) | Reactome | 1 | Immunoregulatory Interactions Between A Lymphoid And A non-Lymphoid Cell (R-HSA-198933) | 118 | +8.685 | 0.731 | 3.803e-18 | 2.837e-16 |
| Up (z > 0) | Reactome | 2 | Interferon Gamma Signaling (R-HSA-877300) | 86 | +7.633 | 0.738 | 2.292e-14 | 9.903e-13 |
| Up (z > 0) | GO BP | 1 | Inflammatory Response (GO:0006954) | 230 | +9.572 | 0.683 | 1.046e-21 | 3.359e-19 |
| Up (z > 0) | GO BP | 2 | Positive Regulation Of Cytokine Production (GO:0001819) | 307 | +9.153 | 0.652 | 5.514e-20 | 1.623e-17 |
| Down (z < 0) | Hallmark | 1 | Oxidative Phosphorylation | 185 | −15.469 | 0.170 | 5.640e-54 | 2.820e-52 |
| Down (z < 0) | Hallmark | 2 | Myc Targets V1 | 196 | −12.093 | 0.250 | 1.156e-33 | 1.444e-32 |
| Down (z < 0) | Hallmark | 3 | E2F Targets | 197 | −8.313 | 0.328 | 9.362e-17 | 5.201e-16 |
| Down (z < 0) | Reactome | 1 | Citric Acid (TCA) Cycle And Respiratory Electron Transport (R-HSA-1428517) | 147 | −12.405 | 0.204 | 2.466e-35 | 3.487e-32 |
| Down (z < 0) | Reactome | 2 | Mitochondrial Translation (R-HSA-5368287) | 88 | −12.293 | 0.121 | 9.916e-35 | 7.011e-32 |
| Down (z < 0) | GO BP | 1 | Mitochondrial Translation (GO:0032543) | 97 | −12.591 | 0.130 | 2.370e-36 | 5.964e-33 |
| Down (z < 0) | GO BP | 2 | Mitochondrial Gene Expression (GO:0140053) | 102 | −12.563 | 0.140 | 3.376e-36 | 5.964e-33 |

### 3.3.2 I² Heterogeneity Stratification & Low-I² Power, Coverage, and Annotation Audit

Among the 2,882 BH-significant genes, 188 exhibit low between-cohort heterogeneity (I² < 25%: 113 up, 75 down), 2,014 have moderate heterogeneity (I² = 25–75%), and 680 have high heterogeneity (I² > 75%: 222 up, 458 down). Across all three libraries, **zero gene sets are enriched among the 188 low-I² (< 25%) significant genes** (minimum BH q = 1.0 for up/all; 0.256 for down in GO BP), whereas moderate-I² genes enrich 17 Hallmark / 144 Reactome / 41 GO BP sets and high-I² genes enrich 7/9/58 (up) and 2/13/20 (down), including Hallmark Interferon Gamma Response (high-I² up q = 1.649e-07) and Oxidative Phosphorylation (high-I² down q = 3.603e-13; competitive MWU on −I² shows OXPHOS members have higher I² than background, z = −3.422, q = 0.00425).

Crucially, independent matched-draw power testing (`results/pathway/audit_lowI2_power.json`) demonstrates that the I² < 25% zero-enrichment result is **primarily a cohort-coverage, annotation, and power limitation rather than evidence for or against a biologically distinct homogeneous core**:
• **Coverage and annotation confounding:** The 188 low-I² significant genes are measured in a **median of 13 cohorts** versus **29 cohorts** for other significant genes (129/188 appear in ≤ 15 cohorts; 81/188 have I² = 0; 22 are absent from one arm entirely), and only **56/188 (29.8%)** appear in any tested pathway set versus **68.6%** of other significant genes (and only 3.2% appear in any Hallmark set, versus 24.7% of all 2,882 significant genes and 26.2% of the other significant genes).
• **Matched-draw null expectation (200 draws per scheme):** Random draws of 188 genes from all 2,882 significant genes yield zero enriched sets 46.5% of the time, whereas **coverage-matched draws yield zero enriched sets 99.5% of the time**, **annotation-matched draws 96.5%**, and **draws matched on both coverage and annotation 100.0% of the time**.
• **Threshold sensitivity:** Restricting to well-covered significant genes (k ≥ 25 cohorts) with I² < 50% (170 genes) recovers **6 significant Hallmark sets** at q ≤ 0.05: Adipogenesis, Fatty Acid Metabolism, Apoptosis, **Oxidative Phosphorylation**, mTORC1 Signaling, and TNF-alpha Signaling via NF-kB (0 in Reactome and GO BP). Thus, while canonical immune and mitochondrial aging pathways clearly carry substantial cross-tissue heterogeneity, the strict I² < 25% stratum lacks the coverage and annotation density needed to rule a homogeneous core in or out.

### 3.3.3 1,000-Permutation Independence-Null Controls & Gene-Correlation VIF Sensitivity Check

To verify test calibration under gene independence, 1,000 random-list permutations (ORA) and 1,000 `meta_z` gene-label permutations (competitive MWU) were executed with full BH re-estimation (`seed = 20261224`; replicated with a fresh seed in the independent audit). Under this **independence-null** benchmark, the empirical any-hit false-positive rate (fraction of permutations producing ≥ 1 BH q ≤ 0.05 set) is **1.4–1.9% for ORA** and **1.9–4.3% for competitive MWU** (fresh-seed audit: 1.3–2.4% ORA, 1.9–3.3% MWU), and observed library-max |z| values (15.47 Hallmark, 12.40 Reactome, 12.59 GO BP) far exceed independence-null maxima (4.75, 4.90, 4.68).

Because gene-label permutations break gene–gene correlation, parametric BH q-values under independence are anti-conservative for co-regulated pathways. As a cohort-level sensitivity check across genes measured in all 31 cohorts (`results/pathway/audit_set_correlation_vif.csv`), within-set mean pairwise correlation of cohort-level Fisher-z age effects is elevated above background (~0): Hallmark median 0.060 (median implied VIF ~4.2), Interferon Gamma Response 0.156 (**implied VIF = 11.15**), Oxidative Phosphorylation 0.165 (**implied VIF = 9.77**), TNF-alpha Signaling via NF-kB 0.119 (**implied VIF = 12.02**), and Inflammatory Response 0.147 (**implied VIF = 7.76**). Dividing each competitive MWU rank z by `sqrt(VIF)` and re-running BH still retains **26/33 Hallmark**, **465/542 Reactome**, and **808/942 GO BP** sets at q ≤ 0.05 (key Hallmark VIF-adjusted q between 9e-6 and 1.3e-3). The VIF file covers only the 1,210 of 4,997 tested sets with at least 10 member genes measured in all 31 cohorts; the remaining **3,787 of 4,997 tested sets**, including **864 of the 1,517 significant sets** (2 Hallmark, 241 Reactome, 621 GO BP), have no VIF estimate and were **left unadjusted (VIF = 1)** in this sensitivity check. Accordingly, extreme independence-null q-values (1e-22 to 1e-52) should be read as relative ranking strength rather than literal probabilities, while the primary biological directions remain robust.

### 3.3.4 Leave-One-Cohort-Out (LOCO) Stability & GEO vs. GTEx Cross-Platform Concordance

Re-pooling the remaining 30 cohorts by DerSimonian–Laird across all 31 leave-one-cohort-out runs confirms high stability: minimum set-level rank-z Spearman correlation versus the full 31-cohort analysis is **0.9938 (Hallmark)**, **0.9868 (Reactome)**, and **0.9922 (GO BP)**, with **1,157 / 1,517** full-analysis significant sets retained at q ≤ 0.05 with the same direction in all 31/31 runs (30/33 Hallmark, 427/542 Reactome, 700/942 GO BP; all headline Hallmark sets retained 31/31).

Comparing separate competitive MWU rankings in **GEO (17 cohorts: 12 microarray, 5 RNA-seq)** versus **GTEx v8 (RNA-seq, 14 tissues)** yields **728 / 1,517** full-analysis significant sets reaching q ≤ 0.05 with the same sign in both arms (**26/33 Hallmark**, **272/542 Reactome**, **430/942 GO BP**), with pathway-level rank-z Spearman concordance of **ρ = 0.960 (Hallmark)**, **0.768 (Reactome)**, and **0.789 (GO BP)**—substantially exceeding gene-level Spearman concordance (ρ = 0.3984 across 20,208 paired genes). In the smaller GTEx gene universe (20,847 genes), 1 Reactome and 5 GO BP sets fall outside the 10–500 size filter; among all testable sets, GTEx directional sign agreement is **100%** (33/33 Hallmark, 541/541 Reactome, 937/937 GO BP). Because both arms belong to the 31-cohort pool—and because the GEO arm is mixed-platform (5 RNA-seq cohorts: GSE165192, GSE175495, GSE214476, GSE263566, GSE293163) with different tissue mix and smaller sample sizes (n = 9–98 vs. GTEx n = 53–796)—these figures measure **cross-platform concordance and stability**, not independent external replication.

# 4\. Pillar 4: Perturbagen Inversion Framework (Legacy Scores Expelled)

## 4.1 Explicit Retirement of Legacy v9.0/v9.1 LINCS L1000 Tables

In v9.0–v9.1, Section 5 reported single-agent LINCS L1000 inversion scores (Rapamycin -0.7300, Resveratrol -0.6375, Metformin -0.5875, Ruxolitinib -0.5875, Torin 1 -0.5420, Trametinib -0.4950) and a multiplicative non-interaction triple-combination alignment score (Fa = 0.96, claiming '96% neutralization'). All of these values are permanently expelled in v10.0 for two independent reasons:  
1\. Obsolete Query Signature: They were derived against the retired 73-gene legacy list rather than the empirically validated 698-gene v10.0 consensus signature.  
2\. Invalid Multiplicative Independence Assumption: Computing E_i(combo) = prod_k (1 - Score_{i,k}) treats overlapping signaling pathways (e.g., mTORC1 inhibition by Rapamycin and AMPK/mTORC1 crosstalk by Metformin) as statistically independent multiplicative events, systematically inflating combination alignment without empirical drug-combination transcriptomic data or pharmacokinetic modeling.

## 4.2 Prospective Perturbagen Query Protocol Anchored to v10.0 Biology

Instead of unverified legacy scores, v10.0 defines a falsifiable prospective connectivity-mapping protocol:  
• Query Vector: Top 150 upregulated and top 150 downregulated cross-platform validated genes from bio/validated_pc1.txt (anchored by upregulated EDA2R, RGS1, FMO3, CP, CCN2, CDKN1A, EFEMP1, FMO2, C5AR1, ATF3, CXCL10 and downregulated ZNF518B, ZDHHC4, BDH1, OPA3, SLC25A23, FITM2, DLAT, MRPS33, TRMT10C, ATP5G3, ATP5J, MDH1, DLD).  
• Scoring Standard: Query against the LINCS L1000 CMap 2020 Touchstone reference using normalized connectivity scores (NCS) and percentile summary scores (tau), stratified by primary human cell lineage rather than pooled across immortalized cancer lines alone.  
• Hypothesis-Driven Target Classes Grounded in v10.0 Data: (i) mitochondrial bioenergetic / OXPHOS-TCA restoration, (ii) p53/EDA2R/CDKN1A senescence-axis modulation, and (iii) ECM/fibrotic (CCN2, EFEMP1) and innate-immune (RGS1, C5AR1, CXCL10) attenuation. All candidate perturbagens remain unscored hypotheses until prospective CMap execution and wet-lab validation are completed.

# 5\. Pillar 5: Verification Roadmap, Wet-Lab Translation & Methodological Self-Critique

## 5.1 Verification Status & Next Execution Phases

• Phase 1 (Data Grounding & Cohort QC) — COMPLETED: 18 GEO accessions live-verified (GSE52237 excluded for missing age; GSE11882 donor-averaged; GSE96750 adult-restricted) + 14 GTEx v8 tissues QC-filtered (SMRIN \>= 6.0, sex + SMTSISCH).  
• Phase 2 (Deterministic Random-Effects Meta-Analysis) — COMPLETED: scripts/run_v10_meta_analysis.py executed across all 31 clean cohorts (n = 6,694 de-confounded samples, 22,746 genes), generating results/pan_tissue_v10_meta_analysis.csv and sex-purged bio/validated_pc1.txt.  
• Phase 2B (v10.1 Pathway, Heterogeneity, Permutation, VIF & LOCO/Concordance Audit) — COMPLETED: Descriptive 698-gene panel ORA, competitive MWU rank enrichment across 4,997 sets, I² stratification with matched-draw power/coverage/annotation analysis, 1,000-permutation independence-null controls + VIF sensitivity check, and 31-fold LOCO + GEO vs. GTEx cross-platform concordance independently verified and integrated into Section 3.3.  
• Phase 3 (Deconvolution & Prospective Perturbagen Query) — PENDING: (a) Build Tabula Sapiens tissue-matched scRNA-seq signature matrices for solid-tissue CIBERSORTx/MuSiC deconvolution; (b) execute prospective LINCS L1000 CMap 2020 query on the v10.0 698-gene panel; (c) incorporate donor-level mixed-effects modeling for multi-tissue GTEx donors (accounting for within-donor cross-tissue correlation).  
• Phase 4 (4-Tier Wet-Lab Validation) — PENDING: Tier 1: RT-qPCR/RNA-seq validation of top v10.0 markers (ZNF518B, EDA2R, BDH1, DLAT, CDKN1A, CCN2) in primary human fibroblasts/endothelial/myoblast aging panels; Tier 2: mitochondrial respirometry (Seahorse OCR/ECAR) & senescence-associated beta-gal assays; Tier 3: primary human organoid/explant dose-response perturbation; Tier 4: pre-registered in vivo mammalian validation.

## 5.2 Candid Methodological Limitations & Self-Critique

1\. Cross-Tissue Donor Overlap in GTEx v8: The 14 GTEx v8 tissues are sampled from overlapping postmortem donors (up to \~838 unique GTEx v8 donors). Standard DerSimonian–Laird treats the 14 GTEx tissues as independent studies, which slightly underestimates random-effects standard errors for GTEx-dominated genes. A three-level hierarchical meta-analysis or donor-clustered mixed model is the rigorous next upgrade.  
2\. High Residual Heterogeneity (I² = 57%–83%): Most top pan-tissue genes exhibit substantial I², reflecting genuine tissue-specific aging rates (e.g., brain vs. artery vs. blood) plus platform differences (microarray dynamic range compression vs. RNA-seq). Random-effects pooling properly widens confidence intervals for this heterogeneity rather than suppressing it, but tissue-stratified sub-meta-analyses remain essential for organ-specific translation.  
3\. GTEx v8 Covariate Scope & Age-Binning: Public GTEx v8 subject phenotypes report age in 10-year bins (20-29 through 70-79, modeled at bin midpoints), introducing classical measurement attenuation, and our model adjusts for sex and SMTSISCH (with SMRIN \>= 6.0 QC) without GTEx PEER latent factors or Hardy death-scale covariates. Adding PEER/SVA latent factors and donor-clustered variance estimators may shift borderline genes near q_BH \~ 0.05.  
4\. Small-n Binary GEO Cohorts: Several GEO cohorts (GSE237029 n=9, GSE214476 n=12, GSE293163 n=15) have small sample sizes and binary contrasts; while Fisher's z variance v_i = 1/(df_i - 1) properly down-weights them, leave-one-cohort-out sensitivity analysis should be routinely inspected for any downstream clinical target.

# 6\. Peer-Reviewed References (Live-Verified DOIs & PMIDs)

1\. Peters MJ et al. (2015). The transcriptional landscape of age in human peripheral blood. Nature Communications 6:8570. DOI: https://doi.org/10.1038/ncomms9570 | PMID: 26490707\. (Benchmark role: Large-scale human peripheral blood transcriptomic aging meta-analysis (n=14,983; 1,497 age-associated genes); TGFBR3 top-50 benchmark.)  
2\. Yang J et al., GTEx Consortium (2015). Synchronized age-related gene expression changes across multiple tissues in human and the link to complex diseases. Scientific Reports 5:15145. DOI: https://doi.org/10.1038/srep15145 | PMID: 26477495\. (Benchmark role: Foundational GTEx multi-tissue aging analysis (9 tissues); establishes tissue-specific vs shared aging modules and mitochondrial/metabolic decline.)  
3\. Palmer D, Fabris F, Doherty A, Freitas AA, de Magalhaes JP (2021). Ageing transcriptome meta-analysis reveals similarities and differences between key mammalian tissues. Aging (Albany NY) 13:3313-3341. DOI: https://doi.org/10.18632/aging.202648 | PMID: 33611312\. (Benchmark role: Mammalian cross-tissue aging meta-analysis across brain, heart, and muscle; verifies EFEMP1, METTL7A, TGFBR3, TYROBP, CCN2, CDKN1A.)  
4\. GTEx Consortium (2020). The GTEx Consortium atlas of genetic regulatory effects across human tissues. Science 369:1318-1330. DOI: https://doi.org/10.1126/science.aaz1776 | PMID: 32913098\. (Benchmark role: Primary GTEx v8 release (17,382 RNA-seq samples, 54 tissues, 838/980 donors) and standard covariate/PEER adjustment framework.)  
5\. de Magalhaes JP, Curado J, Church GM (2009). Meta-analysis of age-related gene expression profiles identifies common signatures of aging. Bioinformatics 25:875-881. DOI: https://doi.org/10.1093/bioinformatics/btp073 | PMID: 19189975\. (Benchmark role: Classic mammalian aging transcriptome meta-analysis establishing inflammation/immune upregulation and mitochondrial/energy-metabolism downregulation.)  
6\. Shokhirev MN, Johnson AA (2021). Modeling the human aging transcriptome across tissues, health status, and sex. Aging Cell 20:e13280. DOI: https://doi.org/10.1111/acel.13280 | PMID: 33336875\. (Benchmark role: Cross-tissue human aging transcriptome modeling across GTEx & public cohorts; demonstrates sex- and tissue-specific aging trajectories.)  
7\. The Tabula Sapiens Consortium, Jones RC et al. (2022). The Tabula Sapiens: A multiple-organ, single-cell transcriptomic atlas of humans. Science 376:eabl4896. DOI: https://doi.org/10.1126/science.abl4896 | PMID: 35549404\. (Benchmark role: Reference human multi-organ scRNA-seq atlas required to build tissue-matched CIBERSORTx custom signature matrices (replacing blood-only LM22).)  
8\. Tacutu R et al. (2018). Human Ageing Genomic Resources: new and updated databases. Nucleic Acids Research 46:D1083-D1090. DOI: https://doi.org/10.1093/nar/gkx1042 | PMID: 29121237\. (Benchmark role: GenAge human curated aging-related gene database (HAGR).)  
9\. Newman AM et al. (2019). Determining cell type abundance and expression from bulk tissues with digital cytometry. Nature Biotechnology 37:773-782. DOI: https://doi.org/10.1038/s41587-019-0114-2 | PMID: 31061481\. (Benchmark role: CIBERSORTx methodology requiring tissue-matched scRNA-seq signature matrices for solid-tissue deconvolution.)  
10\. Johnson WE, Li C, Rabinovic A (2007). Adjusting batch effects in microarray expression data using empirical Bayes methods. Biostatistics 8:118-127. DOI: https://doi.org/10.1093/biostatistics/kxj037 | PMID: 16632515\. (Benchmark role: Parametric empirical Bayes ComBat batch-correction reference.)  
11\. Ritchie ME et al. (2015). limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Research 43:e47. DOI: https://doi.org/10.1093/nar/gkv007 | PMID: 25605792\. (Benchmark role: Empirical Bayes moderated linear modeling (limma/voom) standard for microarray & RNA-seq DE.)  
12\. Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology 15:550. DOI: https://doi.org/10.1186/s13059-014-0550-8 | PMID: 25516281\. (Benchmark role: Negative-binomial GLM standard for raw RNA-seq count differential expression.)  
13\. DerSimonian R, Laird N (1986). Meta-analysis in clinical trials. Controlled Clinical Trials 7(3):177–188. DOI: https://doi.org/10.1016/0197-2456(86)90046-2 | PMID: 3802833\. (Random-effects pooling estimator used in v10.0.)  
14\. Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. Journal of the Royal Statistical Society: Series B 57(1):289–300. DOI: https://doi.org/10.1111/j.2517-6161.1995.tb02031.x. (Multiple-testing FDR control across 22,746 genes.)

