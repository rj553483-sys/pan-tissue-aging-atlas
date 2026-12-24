# Pan-Tissue Aging Atlas v10.0

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25610752.svg)](https://doi.org/10.5281/zenodo.25610752)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

**Empirical Random-Effects Cross-Tissue Meta-Analysis and Methodological Audit**

- **Author:** Jacob J. Rasmussen — Independent Researcher, CVTC STEM Division (Chippewa Valley Technical College), Wisconsin, USA (ORCID: [0009-0009-7084-6523](https://orcid.org/0009-0009-7084-6523))
- **Version:** `v10.0.0` (December 24, 2026)
- **Zenodo Version DOI:** [10.5281/zenodo.25610752](https://doi.org/10.5281/zenodo.25610752)
- **Zenodo Concept DOI (all versions):** [10.5281/zenodo.25610751](https://doi.org/10.5281/zenodo.25610751)
- **License:** Creative Commons Attribution 4.0 International (CC BY 4.0)

## Scope & Empirical Summary

This repository hosts the finalized **Pan-Tissue Aging Atlas v10.0** manuscript, complete 22,746-gene DerSimonian–Laird random-effects meta-analysis table, sex-locus-purged cross-platform consensus panel, ground-truth figures, and reproducibility kit.

Key verified metrics (from `results/v10_meta_analysis_summary.json` and `results/pan_tissue_v10_meta_analysis.csv`):

| Metric | Value |
| :--- | ---: |
| Cohorts pooled | **31** (17 GEO + 14 GTEx v8 tissues) |
| De-confounded samples (`n`) | **6,694** (6,818 primary audited) |
| Genes tested (`k >= 10` cohorts) | **22,746** |
| Significant genes (`q_BH <= 0.05`) | **2,882** |
| Significant genes (`q_BH <= 0.01`) | **1,203** |
| Significant genes (`q_BH <= 0.001`) | **416** |
| Cross-platform validated consensus panel (sex-locus purged) | **698** (`bio/validated_pc1.txt`) |
| GEO vs. GTEx pooled Fisher's `z` correlation (all 20,208 paired genes) | `r = 0.2853` |
| GEO vs. GTEx pooled Fisher's `z` correlation (698 validated genes) | `r = 0.9307` |

## Figures (Generated Directly from Verified v10.0 Tables)

All figures in `figures/` are generated deterministically by `scripts/generate_figures.py` from `results/pan_tissue_v10_meta_analysis.csv`, `results/v10_meta_analysis_summary.json`, and `bio/validated_pc1.txt`:

- `figures/fig1_volcano_random_effects.png` / `.svg` — Random-effects meta-analysis volcano plot across all 22,746 tested genes.
- `figures/fig2_cohort_sample_architecture.png` / `.svg` — De-confounded sample counts across all 31 cohorts (17 GEO + 14 GTEx v8).
- `figures/fig3_cross_platform_concordance.png` / `.svg` — Cross-platform concordance between GEO and GTEx v8 pooled Fisher's `z` estimates.

![Volcano Plot](figures/fig1_volcano_random_effects.png)

## Validity Boundaries & Expelled Legacy Claims

Version 10.0 permanently supersedes v9.1 and explicitly expels:
- All unverified/quarantined legacy gene tables and legacy PC1 rankings;
- Sex-confounded Y/X-linked loci (`SRY`, `RPS4Y1`, `DDX3Y`, `UTY`, `KDM5D`, `EIF1AY`, `ZFY`, `USP9Y`, `TMSB4Y`, `NLGN4Y`, `PRKY`, `XIST`, `TSIX` — 0 retained in `bio/validated_pc1.txt`);
- Unverified LINCS L1000 combination scores.

## Repository Contents

- `Pan-Tissue_Aging_Atlas_v10.0.pdf` — Finalized manuscript PDF
- `Pan-Tissue_Aging_Atlas_v10.0.md` — Finalized manuscript Markdown source
- `REPRODUCIBILITY_KIT_README.md` — Detailed reproducibility documentation
- `results/pan_tissue_v10_meta_analysis.csv` — Full 22,746-gene random-effects summary table
- `results/v10_meta_analysis_summary.json` — Cohort manifest and aggregate summary metrics
- `bio/validated_pc1.txt` — 698-gene cross-platform validated, sex-locus-purged consensus panel
- `data/real_cohort_benchmarks.json` — Cohort-level benchmark metadata
- `scripts/run_v10_meta_analysis.py` — DerSimonian–Laird meta-analysis script
- `scripts/generate_figures.py` — Deterministic ground-truth figure generator
- `checksums.sha256` — SHA-256 verification manifest

## Reproducibility

```bash
# Verify file integrity
sha256sum -c checksums.sha256

# Regenerate all figures directly from verified v10.0 results
python3 scripts/generate_figures.py
```

## Version History

- **v10.0.0 (2026-12-24):** Empirical random-effects meta-analysis across 31 clean cohorts (6,694 de-confounded samples), sex-locus purge, Zenodo archival release (`10.5281/zenodo.25610752`), and ground-truth vector/PNG figures.

## Citation

```bibtex
@misc{rasmussen2026pantissue,
  author       = {Rasmussen, Jacob James},
  title        = {Pan-Tissue Aging Atlas v10.0: Empirical Random-Effects Cross-Tissue Meta-Analysis and Methodological Audit},
  year         = {2026},
  month        = dec,
  version      = {10.0.0},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25610752},
  url          = {https://doi.org/10.5281/zenodo.25610752}
}
```
