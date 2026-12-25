# Pan-Tissue Aging Atlas v10.1

<!-- SCOPE-BOX-START -->
> **Scope & Limitations (v10.1.1 — Cross-Tissue Meta-Analysis & Pathway Audit):**
> - **Claim tested:** Whether a 31-cohort (17 GEO + 14 GTEx v8, 22,746 genes) DerSimonian–Laird meta-analysis and competitive pathway audit recover reproducible cross-tissue aging signatures and quantify heterogeneity ($I^2$) and gene-correlation inflation.
> - **Not proven:** Causal aging mechanisms, cell-type-resolved single-cell trajectories, or full cohort-level gene-correlation independence (partial VIF bound applied across available cohort matrices).
> - **What would falsify it:** Independent prospective multi-tissue cohorts or single-cell deconvolution showing that the 698-gene consensus panel or VIF-surviving pathways invert direction or collapse to cell-composition artifacts.
<!-- SCOPE-BOX-END -->

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25610751.svg)](https://doi.org/10.5281/zenodo.25610751)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

**Empirical Random-Effects Cross-Tissue Meta-Analysis, Pathway Enrichment, and Methodological Audit**

- **Author:** Jacob J. Rasmussen — Independent Researcher, Wisconsin, USA (ORCID: [0009-0009-7084-6523](https://orcid.org/0009-0009-7084-6523))
- **Version:** `v10.1.1` (December 24, 2026)
- **Zenodo Concept DOI (all versions):** [10.5281/zenodo.25610751](https://doi.org/10.5281/zenodo.25610751)
- **Prior v10.0.0 Archive DOI:** [10.5281/zenodo.25610752](https://doi.org/10.5281/zenodo.25610752)   
- **Zenodo Version DOI (v10.1.0):** [10.5281/zenodo.25618325](https://doi.org/10.5281/zenodo.25618325)
- **License:** Creative Commons Attribution 4.0 International (CC BY 4.0)

## Scope & Empirical Summary

This repository hosts the **Pan-Tissue Aging Atlas v10.1** manuscript, the locked 22,746-gene DerSimonian–Laird random-effects meta-analysis table, the sex-locus-purged 698-gene cross-platform consensus panel, independently audited pathway enrichment / I² heterogeneity / permutation / VIF / LOCO & cross-platform concordance tables, 300-DPI figures, and the reproducibility/verification kit.

Key verified metrics:

| Metric | Value |
| :--- | ---: |
| Cohorts pooled | **31** (17 GEO [12 microarray, 5 RNA-seq] + 14 GTEx v8 RNA-seq tissues) |
| De-confounded samples (`n`) | **6,694** (6,818 primary audited) |
| Genes tested (`k >= 10` cohorts) | **22,746** |
| Significant genes (`q_BH <= 0.05` / `0.01` / `0.001`) | **2,882** / **1,203** / **416** |
| Cross-platform validated consensus panel (sex-locus purged) | **698** (`bio/validated_pc1.txt`) |
| Gene-level GEO vs. GTEx concordance (20,208 paired genes) | Pearson `r = 0.2853`, Spearman `ρ = 0.3984` |
| Competitive MWU pathway sets tested (10–500 bg genes) | **4,997** (50 Hallmark, 1,414 Reactome, 3,533 GO BP) |
| Competitive MWU sets at `q_BH <= 0.05` (independence null) | **33** Hallmark / **542** Reactome / **942** GO BP (**1,517** total) |
| Sets surviving cohort-level gene-correlation VIF sensitivity check | **26/33** Hallmark / **465/542** Reactome / **808/942** GO BP |
| 1,000-permutation independence-null any-hit FPR | **1.4–1.9%** (ORA), **1.9–4.3%** (competitive MWU) |
| 31-fold LOCO min set rank-`z` Spearman `ρ` | **0.9938** (Hallmark), **0.9868** (Reactome), **0.9922** (GO BP) |
| GEO vs. GTEx cross-platform pathway concordance (`q <= 0.05`, same sign in both) | **728 / 1,517** (26/33 H, 272/542 R, 430/942 GO; `ρ = 0.768–0.960`) |

## Figures (Generated Directly from Verified Tables)

- `figures/fig1_volcano_random_effects.png` / `.svg` — Random-effects meta-analysis volcano plot (22,746 genes).
- `figures/fig2_cohort_sample_architecture.png` / `.svg` — De-confounded sample counts across 31 cohorts.
- `figures/fig3_cross_platform_concordance.png` / `.svg` — Gene-level GEO vs. GTEx v8 concordance.
- `figures/fig4_pathway_enrichment_dotplot.png` (300 DPI) — Strictly `p`-sorted descriptive 698-gene panel ORA and competitive MWU rank enrichment across Hallmark, Reactome, and GO BP.
- `figures/fig5_heterogeneity_I2_stratification.png` (300 DPI) — `I²` heterogeneity stratification of pathway enrichment (with coverage/annotation power caveats for `I² < 25%`).
- `figures/fig6_permutation_loco_concordance.png` (300 DPI) — 1,000-permutation independence-null controls, 31-fold LOCO retention, and GEO (17 cohorts: 12 microarray, 5 RNA-seq) vs. GTEx v8 cross-platform concordance.

![Pathway Enrichment](figures/fig4_pathway_enrichment_dotplot.png)

## Validity Boundaries & Expelled Legacy Claims

Version 10.1 preserves all v10.0 validity boundaries and explicitly expels legacy v9.0/v9.1 unverified gene tables, sex-confounded Y/X-linked loci, and unverified LINCS L1000 combination scores. In addition, v10.1 qualifies:
- 698-gene panel ORA as **descriptive** (selection circularity);
- Rank enrichment strictly as **competitive Mann–Whitney U** (not weighted GSEA);
- `I² < 25%` zero enrichment (188 genes) as primarily a **coverage, annotation, and power** limitation (median 13 vs. 29 cohorts; 29.8% vs. 68.6% annotated; 99.5–100% zero-enrichment in matched draws);
- Extreme independence-null `q`-values (`< 1e-20`) as relative ranking strength subject to gene–gene correlation (VIF sensitivity check reported);
- GEO vs. GTEx agreement as **cross-platform concordance** (not independent replication), with GEO accurately labelled as mixed-platform (12 microarray, 5 RNA-seq).

## Reproducibility & Verification

```bash
# Verify file integrity
sha256sum -c checksums.sha256

# Run automated v10.1 audit & verification suite
python3 scripts/verify_v10_1.py

# Regenerate figures and rebuild PDF
python3 scripts/generate_figures.py
python3 scripts/generate_pathway_figures.py
python3 scripts/build_pdf.py
```

## Version History

- **v10.1.0 (2026-12-24):** Integrated independently audited pathway enrichment (descriptive ORA + competitive MWU), `I²` heterogeneity stratification with matched-draw coverage/annotation power audit, 1,000-permutation independence-null controls + gene-correlation VIF sensitivity check, 31-fold LOCO stability, GEO (12 microarray, 5 RNA-seq) vs. GTEx v8 cross-platform concordance, three 300-DPI figures (`fig4`–`fig6`), and automated verification suite (`scripts/verify_v10_1.py`). Locked v10.0 meta-analysis CSV and 698-gene panel unchanged.
- **v10.0.0 (2026-12-24):** Empirical random-effects meta-analysis across 31 clean cohorts (6,694 de-confounded samples), sex-locus purge, Zenodo archival release (`10.5281/zenodo.25610752`), and ground-truth figures (`fig1`–`fig3`).
