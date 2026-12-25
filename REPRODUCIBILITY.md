# Reproducibility & Artifact Lineage — Pan-Tissue Aging Atlas (v10.1.1)

**Author:** Jacob J. Rasmussen — Independent Researcher, Wisconsin, USA (ORCID: 0009-0009-7084-6523)
**Concept DOI:** 10.5281/zenodo.25610751

## Environment
Install dependencies with `python3 -m pip install -r requirements.txt`.

## Script-to-Artifact Map
| Artifact | Generator Script | Primary Locked Inputs | Deterministic / Seed | Runtime |
|---|---|---|---|---|
| `figures/fig1_volcano_random_effects.*`, `fig2_cohort_sample_architecture.*`, `fig3_cross_platform_concordance.*` | `scripts/generate_figures.py` | `results/pan_tissue_v10_meta_analysis.csv`, `results/v10_meta_analysis_summary.json`, `bio/validated_pc1.txt` | Deterministic (no RNG) | ~4 s |
| `results/pathway_enrichment_*.csv`, `results/vif_sensitivity_*.csv`, `results/loco_*.csv` | `scripts/run_pathway_analysis.py` | Locked v10.0 meta-analysis CSV + gene sets | Seeded (1,000 permutations) | ~25 s |
| `figures/fig4_*` – `fig6_*` (300 DPI) | `scripts/generate_pathway_figures.py` | `results/*.csv` | Deterministic | ~5 s |
| `Pan-Tissue_Aging_Atlas_v10.1.pdf` | `scripts/build_pdf.py` | `Pan-Tissue_Aging_Atlas_v10.1.md` + `figures/*.png` | Deterministic | ~6 s |
| Full verification & checksum audit | `scripts/verify_v10_1.py` & `sha256sum -c checksums.sha256` | All tables, CSVs, figures | Deterministic | ~3 s |

## Full Reproduction
Run `python3 scripts/generate_figures.py && python3 scripts/build_pdf.py && python3 scripts/verify_v10_1.py && sha256sum -c checksums.sha256`.
