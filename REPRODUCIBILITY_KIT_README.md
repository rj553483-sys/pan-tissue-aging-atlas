# Pan-Tissue Aging Atlas v10.1 — Bioinformatics Reproducibility Kit

**Status: EXECUTED, INDEPENDENTLY AUDITED & VERIFIED.** Differential expression across 17 verified NCBI GEO cohorts (12 microarray, 5 RNA-seq) + 14 GTEx v8 RNA-seq tissues (6,818 primary profiles; 6,694 de-confounded independent samples), the locked 22,746-gene **DerSimonian–Laird random-effects cross-tissue meta-analysis**, and the v10.1 **pathway enrichment, `I²` heterogeneity power audit, independence-null permutation, VIF sensitivity, and LOCO / cross-platform concordance suite** have been executed deterministically and verified.

## Contents

| Path | Purpose |
| --- | --- |
| `Pan-Tissue_Aging_Atlas_v10.1.md` / `.pdf` | Complete *Pan-Tissue Aging Atlas v10.1* manuscript with embedded Figures 1–6 |
| `scripts/run_v10_meta_analysis.py` | Deterministic 31-cohort DerSimonian–Laird random-effects meta-analysis and sex-locus purging |
| `scripts/run_pathway_analysis.py` | Core ORA, competitive MWU rank enrichment, and `I²` heterogeneity stratification |
| `scripts/run_stage1_completion.py` | Table recomputation verification, 1,000-permutation independence-null controls, and 31-fold LOCO / cross-platform concordance |
| `scripts/generate_figures.py` / `scripts/generate_pathway_figures.py` | Deterministic ground-truth figure generators (`fig1`–`fig6`, 300 DPI) |
| `scripts/build_pdf.py` | Deterministic WeasyPrint Markdown-to-PDF manuscript builder |
| `scripts/verify_v10_1.py` | Automated integrity, checksum, figure DPI, table-sorting, and guardrail test suite |
| `results/pan_tissue_v10_meta_analysis.csv` | Locked 22,746-gene meta-analysis table (SHA-256: `e4dc141bbda1f2c60b7d2f89e48ce167c7ad56684b46243e3be2e6c1a19cbad7`) |
| `results/v10_meta_analysis_summary.json` | Machine-readable meta-analysis summary |
| `results/pathway/` | Audited ORA, competitive MWU, `I²` stratification, low-`I²` power audit, permutation, VIF sensitivity, LOCO, and cross-platform concordance tables |
| `bio/validated_pc1.txt` | Locked sex-locus-purged 698-gene consensus panel (SHA-256: `00a26b1960ce011b13cbe81f4b4f888dc9181dad17679923d5b3ff7f531443e0`) |
| `data/real_cohort_benchmarks.json` | Cohort DE benchmark metadata |
| `checksums.sha256` | Complete SHA-256 verification manifest |

## Reproducing & Verifying v10.1

```bash
sha256sum -c checksums.sha256
python3 scripts/verify_v10_1.py
python3 scripts/generate_pathway_figures.py
python3 scripts/build_pdf.py
```
