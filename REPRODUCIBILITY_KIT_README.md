# Pan-Tissue Aging Atlas v10.0 — Bioinformatics Reproducibility Kit

**Status: EXECUTED & VERIFIED.** Differential expression across 17 verified NCBI GEO cohorts + 14 GTEx v8 tissues (6,818 primary profiles; 6,694 de-confounded independent samples) and the full **DerSimonian–Laird random-effects cross-tissue meta-analysis** (22,746 genes with k >= 10) have been executed deterministically. All legacy quarantined tables and `SRY` sex-locus artifacts have been permanently expelled.

## Contents

| Path | Purpose |
| --- | --- |
| `Pan-Tissue_Aging_Atlas_v10.0.md` / `.docx` / `.pdf` | Complete *Pan-Tissue Aging Atlas v10.0* manuscript with empirical random-effects tables, transparent 10-gene failure audit, honest LM22/Tabula Sapiens scope, and 14 verified references |
| `scripts/reproduce_pan_tissue_de.py` | Cohort-level GEO & GTEx v8 download, QC (`SMRIN >= 6.0`, `sex + SMTSISCH`), and OLS DE pipeline |
| `scripts/run_v10_meta_analysis.py` | Deterministic 31-cohort DerSimonian–Laird random-effects meta-analysis (`Fisher's z` primary + continuous `log2/decade` secondary) and sex-locus purging |
| `results/pan_tissue_v10_meta_analysis.csv` | Full 22,746-gene meta-analysis table (SHA-256: `e4dc141bbda1f2c60b7d2f89e48ce167c7ad56684b46243e3be2e6c1a19cbad7`) |
| `results/v10_meta_analysis_summary.json` | Machine-readable summary of top overall, cross-platform validated, mitochondrial, and legacy-audit statistics |
| `bio/validated_pc1.txt` | Sex-locus-purged 698-gene cross-platform validated pan-tissue consensus panel (SRY removed; SHA-256: `00a26b1960ce011b13cbe81f4b4f888dc9181dad17679923d5b3ff7f531443e0`) |
| `data/verified_geo_gtex_accessions.json` | Live-verified NCBI GEO & GTEx v8 accession manifest |
| `data/real_cohort_benchmarks.json` | 33-table cohort DE benchmark & 12 live-verified peer citations |
| `scripts/requirements_de.txt` | Pinned-minimum Python dependencies |

## Reproducing the v10.0 Meta-Analysis

    python3 scripts/run_v10_meta_analysis.py
