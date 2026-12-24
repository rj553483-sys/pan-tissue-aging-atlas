#!/usr/bin/env python3
"""
Pan-Tissue Aging Atlas v10.0 — DerSimonian-Laird Random-Effects Cross-Tissue Meta-Analysis
Author: Jacob J. Rasmussen (Independent Researcher, CVTC STEM Division; ORCID: 0009-0009-7084-6523)

Reproducible random-effects meta-analysis across 31 clean, de-confounded empirical human cohorts:
  - 17 NCBI GEO cohorts (n = 603 de-confounded independent samples; derived from 727 primary profiles):
      * GSE11882_individual_level (n = 57 unique donors; replaces 173-sample multi-region GSE11882)
      * GSE96750_age_ge18 (n = 49 adult donors >= 18y; replaces 57-sample mixed-pediatric GSE96750)
      * 15 remaining primary GEO cohorts (GSE52237 excluded: no donor age in public GEO matrix)
  - 14 GTEx v8 tissues (n = 6,091 QC-passed samples, SMRIN >= 6.0, adjusted for sex + SMTSISCH)
  - Total: 31 cohorts, 6,694 de-confounded independent human samples (6,818 primary samples audited).

Statistical method:
  1. Primary 31-cohort scale-free meta-analysis:
     Each cohort's OLS age t-statistic is converted to partial correlation r_i = t_i / sqrt(t_i^2 + df_i),
     where df_i = n_i - 2 - k_cov_i, and Fisher's z_i = atanh(r_i) with sampling variance v_i = 1 / (df_i - 1).
     DerSimonian-Laird (1986) random-effects pooling is run for all genes present in >= 10 cohorts,
     yielding pooled Fisher's z (theta_RE), pooled partial r (r_RE), SE_RE, 95% CI, Cochran's Q, p_Q,
     tau^2, I^2 (%), meta-z, two-sided p_meta, and Benjamini-Hochberg q_BH.
  2. Secondary 22-cohort continuous-age slope meta-analysis (8 continuous GEO + 14 GTEx v8):
     DerSimonian-Laird random-effects pooling of age_slope_per_decade (log2 expression / decade),
     with SE_i = |slope_i / t_i| and v_i = SE_i^2.
  3. Cross-platform replication sub-analyses: separate DL random-effects pooling for GEO-only (17 cohorts)
     and GTEx-only (14 tissues).
  4. Purged consensus gene panel export to bio/validated_pc1.txt with SRY and sex-linked loci removed.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

RESULTS_DIR = Path(os.environ.get("COHORT_DE_RESULTS_DIR", str(Path(__file__).resolve().parent.parent / "data" / "cohort_de_results")))
OUT_ROOT = Path(__file__).resolve().parent.parent
OUT_RESULTS = OUT_ROOT / "results"
OUT_BIO = OUT_ROOT / "bio"

# 31 clean, de-confounded cohorts (GSE52237 excluded; GSE11882 -> individual_level; GSE96750 -> age_ge18)
COHORTS: List[Dict] = [
    # 17 GEO cohorts (603 independent samples)
    {"cohort": "GSE106940", "file": "GSE106940_gene_level_DE.csv", "source": "GEO", "design": "binary", "n": 20, "k_cov": 1, "tissue": "Skin (dermis + epidermis)"},
    {"cohort": "GSE107037", "file": "GSE107037_gene_level_DE.csv", "source": "GEO", "design": "continuous", "n": 33, "k_cov": 1, "tissue": "Liver"},
    {"cohort": "GSE11882_individual_level", "file": "GSE11882_individual_level_gene_level_DE.csv", "source": "GEO", "design": "continuous", "n": 57, "k_cov": 1, "tissue": "Brain (donor-averaged, 4 regions)"},
    {"cohort": "GSE133815", "file": "GSE133815_gene_level_DE.csv", "source": "GEO", "design": "continuous", "n": 23, "k_cov": 1, "tissue": "Liver"},
    {"cohort": "GSE152738", "file": "GSE152738_gene_level_DE.csv", "source": "GEO", "design": "binary", "n": 58, "k_cov": 0, "tissue": "Liver"},
    {"cohort": "GSE165192", "file": "GSE165192_gene_level_DE.csv", "source": "GEO", "design": "continuous", "n": 85, "k_cov": 0, "tissue": "Lung (distal, RNA-seq)"},
    {"cohort": "GSE175495", "file": "GSE175495_gene_level_DE.csv", "source": "GEO", "design": "binary", "n": 22, "k_cov": 0, "tissue": "Adipose (subcutaneous, RNA-seq)"},
    {"cohort": "GSE18876", "file": "GSE18876_gene_level_DE.csv", "source": "GEO", "design": "continuous", "n": 98, "k_cov": 0, "tissue": "Skin (non-sun-exposed, males)"},
    {"cohort": "GSE214476", "file": "GSE214476_gene_level_DE.csv", "source": "GEO", "design": "binary", "n": 12, "k_cov": 0, "tissue": "Endothelial cells (RNA-seq)"},
    {"cohort": "GSE237029", "file": "GSE237029_gene_level_DE.csv", "source": "GEO", "design": "binary", "n": 9, "k_cov": 0, "tissue": "PBMC (males)"},
    {"cohort": "GSE263566", "file": "GSE263566_gene_level_DE.csv", "source": "GEO", "design": "binary", "n": 16, "k_cov": 0, "tissue": "Heart left ventricle (RNA-seq)"},
    {"cohort": "GSE293163", "file": "GSE293163_gene_level_DE.csv", "source": "GEO", "design": "binary", "n": 15, "k_cov": 0, "tissue": "PBMC (baseline, RNA-seq)"},
    {"cohort": "GSE32719", "file": "GSE32719_gene_level_DE.csv", "source": "GEO", "design": "continuous", "n": 27, "k_cov": 0, "tissue": "Bone-marrow HSCs"},
    {"cohort": "GSE38718", "file": "GSE38718_gene_level_DE.csv", "source": "GEO", "design": "binary", "n": 22, "k_cov": 1, "tissue": "Skeletal muscle"},
    {"cohort": "GSE53890", "file": "GSE53890_gene_level_DE.csv", "source": "GEO", "design": "continuous", "n": 41, "k_cov": 1, "tissue": "Brain frontal cortex"},
    {"cohort": "GSE67098", "file": "GSE67098_gene_level_DE.csv", "source": "GEO", "design": "continuous", "n": 16, "k_cov": 2, "tissue": "Epidermis (dispase-separated)"},
    {"cohort": "GSE96750_age_ge18", "file": "GSE96750_age_ge18_gene_level_DE.csv", "source": "GEO", "design": "continuous", "n": 49, "k_cov": 1, "tissue": "Heart left ventricle (adults >=18y)"},
    # 14 GTEx v8 tissues (6,091 samples)
    {"cohort": "GTEx_v8_Adipose_Subcutaneous", "file": "GTEx_v8_Adipose_Subcutaneous_gene_level_DE.csv", "source": "GTEx", "design": "continuous", "n": 592, "k_cov": 2, "tissue": "Adipose - Subcutaneous"},
    {"cohort": "GTEx_v8_Artery_Aorta", "file": "GTEx_v8_Artery_Aorta_gene_level_DE.csv", "source": "GTEx", "design": "continuous", "n": 393, "k_cov": 2, "tissue": "Artery - Aorta"},
    {"cohort": "GTEx_v8_Artery_Tibial", "file": "GTEx_v8_Artery_Tibial_gene_level_DE.csv", "source": "GTEx", "design": "continuous", "n": 619, "k_cov": 2, "tissue": "Artery - Tibial"},
    {"cohort": "GTEx_v8_Brain_Cortex", "file": "GTEx_v8_Brain_Cortex_gene_level_DE.csv", "source": "GTEx", "design": "continuous", "n": 217, "k_cov": 2, "tissue": "Brain - Cortex"},
    {"cohort": "GTEx_v8_Brain_Frontal_Cortex_BA9", "file": "GTEx_v8_Brain_Frontal_Cortex_BA9_gene_level_DE.csv", "source": "GTEx", "design": "continuous", "n": 186, "k_cov": 2, "tissue": "Brain - Frontal Cortex (BA9)"},
    {"cohort": "GTEx_v8_Brain_Hippocampus", "file": "GTEx_v8_Brain_Hippocampus_gene_level_DE.csv", "source": "GTEx", "design": "continuous", "n": 164, "k_cov": 2, "tissue": "Brain - Hippocampus"},
    {"cohort": "GTEx_v8_Heart_Left_Ventricle", "file": "GTEx_v8_Heart_Left_Ventricle_gene_level_DE.csv", "source": "GTEx", "design": "continuous", "n": 369, "k_cov": 2, "tissue": "Heart - Left Ventricle"},
    {"cohort": "GTEx_v8_Kidney_Cortex", "file": "GTEx_v8_Kidney_Cortex_gene_level_DE.csv", "source": "GTEx", "design": "continuous", "n": 53, "k_cov": 2, "tissue": "Kidney - Cortex"},
    {"cohort": "GTEx_v8_Liver", "file": "GTEx_v8_Liver_gene_level_DE.csv", "source": "GTEx", "design": "continuous", "n": 193, "k_cov": 2, "tissue": "Liver"},
    {"cohort": "GTEx_v8_Lung", "file": "GTEx_v8_Lung_gene_level_DE.csv", "source": "GTEx", "design": "continuous", "n": 528, "k_cov": 2, "tissue": "Lung"},
    {"cohort": "GTEx_v8_Muscle_Skeletal", "file": "GTEx_v8_Muscle_Skeletal_gene_level_DE.csv", "source": "GTEx", "design": "continuous", "n": 796, "k_cov": 2, "tissue": "Muscle - Skeletal"},
    {"cohort": "GTEx_v8_Skin_Not_Sun_Exposed_Suprapubic", "file": "GTEx_v8_Skin_Not_Sun_Exposed_Suprapubic_gene_level_DE.csv", "source": "GTEx", "design": "continuous", "n": 568, "k_cov": 2, "tissue": "Skin - Not Sun Exposed (Suprapubic)"},
    {"cohort": "GTEx_v8_Skin_Sun_Exposed_Lower_leg", "file": "GTEx_v8_Skin_Sun_Exposed_Lower_leg_gene_level_DE.csv", "source": "GTEx", "design": "continuous", "n": 667, "k_cov": 2, "tissue": "Skin - Sun Exposed (Lower leg)"},
    {"cohort": "GTEx_v8_Whole_Blood", "file": "GTEx_v8_Whole_Blood_gene_level_DE.csv", "source": "GTEx", "design": "continuous", "n": 746, "k_cov": 2, "tissue": "Whole Blood"},
]

# Known HGNC symbol harmonizations across older GPL570 vs GENCODE v26
ALIAS_MAP = {
    "CTGF": "CCN2",
    "HIST1H2BD": "H2BC5",
    "USMG5": "ATP5MD",
    "ATP5G3": "ATP5MC3",
    "ATP5J": "ATP5PF",
    "C14ORF2": "ATP5MPL",
}
# Keep canonical alias mapping optional/tracked; for direct comparison with v9.1/bench reports we harmonize CTGF->CCN2
# and preserve primary symbols while checking if aliases split cohorts.

SEX_PURGE_LOCI = {
    "SRY", "RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "ZFY", "USP9Y",
    "TMSB4Y", "NLGN4Y", "PRKY", "TXLNGY", "TTTY14", "TTTY15", "XIST", "TSIX"
}

UNSUPPORTED_10 = [
    "CRIM1", "EEF1A2", "EFNB2", "GREM1", "LINC00312",
    "MCAM", "MIR6787", "PDZD2", "RBP4", "SLIT2"
]

LEGACY_15_SUPPORTED = [
    "ATF3", "C5AR1", "EFEMP1", "FGR", "FMO2", "HIST1H2BD", "HMGA1",
    "METTL7A", "MIF", "MNDA", "PIK3R1", "S100P", "SLPI", "TGFBR3", "TYROBP"
]

APEX_10 = [
    "G0S2", "LYZ", "CCN2", "CXCL10", "CDKN1A",
    "S100A8", "IRAK1", "ACO1", "TMEM45A", "S100A9"
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = p.size
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty_like(q)
    out[order] = q
    return out


def dersimonian_laird(y: np.ndarray, v: np.ndarray) -> Tuple[float, float, float, float, float, float, float, float]:
    """
    Exact DerSimonian-Laird (1986) random-effects meta-analysis.
    Returns: (theta_RE, se_RE, z_meta, p_meta, Q, p_Q, tau2, I2_pct)
    """
    k = y.size
    if k == 0:
        return (np.nan,) * 8
    if k == 1:
        se = math.sqrt(v[0])
        z = y[0] / se if se > 0 else np.nan
        p = float(2.0 * stats.norm.sf(abs(z))) if np.isfinite(z) else np.nan
        return (float(y[0]), se, float(z), p, 0.0, 1.0, 0.0, 0.0)

    w = 1.0 / v
    sw = float(np.sum(w))
    theta_fe = float(np.sum(w * y) / sw)
    Q = float(np.sum(w * (y - theta_fe) ** 2))
    df_q = k - 1
    p_Q = float(stats.chi2.sf(Q, df_q))
    C = sw - float(np.sum(w ** 2)) / sw
    tau2 = max(0.0, (Q - df_q) / C) if C > 0 else 0.0
    I2_pct = max(0.0, (Q - df_q) / Q) * 100.0 if Q > 0 else 0.0

    w_re = 1.0 / (v + tau2)
    sw_re = float(np.sum(w_re))
    theta_re = float(np.sum(w_re * y) / sw_re)
    se_re = math.sqrt(1.0 / sw_re)
    z_meta = theta_re / se_re if se_re > 0 else np.nan
    p_meta = float(2.0 * stats.norm.sf(abs(z_meta))) if np.isfinite(z_meta) else np.nan
    return (theta_re, se_re, float(z_meta), p_meta, Q, p_Q, tau2, I2_pct)


def load_cohort(meta: Dict) -> pd.DataFrame:
    path = RESULTS_DIR / meta["file"]
    df = pd.read_csv(path)
    gene_col = df.columns[0]
    df = df.rename(columns={gene_col: "gene"})
    df["gene"] = df["gene"].astype(str).str.strip().str.upper()
    # Harmonize CTGF -> CCN2 (official HGNC) only if CCN2 not already present
    if "CTGF" in set(df["gene"]) and "CCN2" not in set(df["gene"]):
        df.loc[df["gene"] == "CTGF", "gene"] = "CCN2"
    df = df.dropna(subset=["gene", "t_stat", "age_slope_per_decade", "p_value", "q_value_BH"])
    df = df[np.isfinite(df["t_stat"]) & np.isfinite(df["age_slope_per_decade"])]
    # Deduplicate any duplicate gene symbols by keeping row with smallest p-value
    df = df.sort_values("p_value").drop_duplicates(subset=["gene"], keep="first")

    df_resid = meta["n"] - 2 - meta["k_cov"]
    if df_resid <= 1:
        raise ValueError(f"Invalid residual df={df_resid} for {meta['cohort']}")

    t = df["t_stat"].to_numpy(dtype=float)
    r = t / np.sqrt(t ** 2 + df_resid)
    r = np.clip(r, -0.999999, 0.999999)
    z = np.arctanh(r)
    v_z = np.full_like(z, 1.0 / (df_resid - 1.0))

    slope = df["age_slope_per_decade"].to_numpy(dtype=float)
    # SE of slope_per_decade = |slope / t| when |t| > 1e-12
    with np.errstate(divide="ignore", invalid="ignore"):
        se_slope = np.where(np.abs(t) > 1e-9, np.abs(slope / t), np.nan)
    v_slope = se_slope ** 2

    out = pd.DataFrame({
        "gene": df["gene"].to_numpy(),
        "cohort": meta["cohort"],
        "source": meta["source"],
        "design": meta["design"],
        "z": z,
        "v_z": v_z,
        "slope_decade": slope,
        "v_slope": v_slope,
        "t_stat": t,
        "q_bh_cohort": df["q_value_BH"].to_numpy(dtype=float),
    })
    return out


def main() -> None:
    OUT_RESULTS.mkdir(parents=True, exist_ok=True)
    OUT_BIO.mkdir(parents=True, exist_ok=True)

    frames = []
    cohort_manifest = []
    for meta in COHORTS:
        p = RESULTS_DIR / meta["file"]
        df = load_cohort(meta)
        frames.append(df)
        cohort_manifest.append({
            **meta,
            "df_resid": meta["n"] - 2 - meta["k_cov"],
            "n_genes": int(len(df)),
            "csv_sha256": sha256_file(p),
        })

    all_df = pd.concat(frames, ignore_index=True)
    print(f"Loaded {len(COHORTS)} clean cohorts ({sum(c['n'] for c in COHORTS)} de-confounded samples); total gene-cohort rows: {len(all_df):,}")

    # Group by gene and run DL random-effects meta-analysis for all genes with >= 10 cohorts
    rows = []
    for gene, grp in all_df.groupby("gene", sort=False):
        k = len(grp)
        if k < 10:
            continue

        z_arr = grp["z"].to_numpy()
        vz_arr = grp["v_z"].to_numpy()
        theta_re, se_re, z_meta, p_meta, Q, p_Q, tau2, I2 = dersimonian_laird(z_arr, vz_arr)
        r_re = math.tanh(theta_re)
        ci_lo = theta_re - 1.959963984540054 * se_re
        ci_hi = theta_re + 1.959963984540054 * se_re

        # Sub-analyses: GEO only & GTEx only
        geo_g = grp[grp["source"] == "GEO"]
        gtex_g = grp[grp["source"] == "GTEx"]
        n_geo = len(geo_g)
        n_gtex = len(gtex_g)
        if n_geo >= 2:
            geo_th, geo_se, geo_zm, geo_pm, _, _, _, geo_I2 = dersimonian_laird(geo_g["z"].to_numpy(), geo_g["v_z"].to_numpy())
        else:
            geo_th, geo_se, geo_zm, geo_pm, geo_I2 = (np.nan,) * 5
        if n_gtex >= 2:
            gtex_th, gtex_se, gtex_zm, gtex_pm, _, _, _, gtex_I2 = dersimonian_laird(gtex_g["z"].to_numpy(), gtex_g["v_z"].to_numpy())
        else:
            gtex_th, gtex_se, gtex_zm, gtex_pm, gtex_I2 = (np.nan,) * 5

        # Secondary continuous-age-only slope per decade DL meta-analysis
        cont_g = grp[(grp["design"] == "continuous") & np.isfinite(grp["v_slope"]) & (grp["v_slope"] > 0)]
        n_cont = len(cont_g)
        if n_cont >= 5:
            sl_re, sl_se, sl_zm, sl_pm, _, _, _, sl_I2 = dersimonian_laird(cont_g["slope_decade"].to_numpy(), cont_g["v_slope"].to_numpy())
        else:
            sl_re, sl_se, sl_zm, sl_pm, sl_I2 = (np.nan,) * 5

        # Directional and cohort-level BH-FDR counts
        sig_mask = grp["q_bh_cohort"].to_numpy() <= 0.05
        n_sig = int(np.sum(sig_mask))
        n_sig_up = int(np.sum(sig_mask & (z_arr > 0)))
        n_sig_down = int(np.sum(sig_mask & (z_arr < 0)))
        n_dir_up = int(np.sum(z_arr > 0))
        n_dir_down = int(np.sum(z_arr < 0))
        maj_dir = "up" if theta_re >= 0 else "down"
        dir_cons_all = (n_dir_up if maj_dir == "up" else n_dir_down) / k
        dir_cons_sig = (max(n_sig_up, n_sig_down) / n_sig) if n_sig > 0 else np.nan

        rows.append({
            "gene": gene,
            "n_cohorts": k,
            "n_geo": n_geo,
            "n_gtex": n_gtex,
            "direction": maj_dir,
            "theta_RE_fisher_z": theta_re,
            "SE_RE": se_re,
            "CI95_lo": ci_lo,
            "CI95_hi": ci_hi,
            "pooled_r_RE": r_re,
            "meta_z": z_meta,
            "p_meta": p_meta,
            "cochran_Q": Q,
            "p_Q": p_Q,
            "tau2": tau2,
            "I2_pct": I2,
            "n_sig_q05": n_sig,
            "n_sig_up": n_sig_up,
            "n_sig_down": n_sig_down,
            "n_dir_up": n_dir_up,
            "n_dir_down": n_dir_down,
            "dir_consistency_all": dir_cons_all,
            "dir_consistency_sig": dir_cons_sig,
            "geo_theta_RE": geo_th,
            "geo_meta_z": geo_zm,
            "geo_p_meta": geo_pm,
            "geo_I2_pct": geo_I2,
            "gtex_theta_RE": gtex_th,
            "gtex_meta_z": gtex_zm,
            "gtex_p_meta": gtex_pm,
            "gtex_I2_pct": gtex_I2,
            "n_cont_cohorts": n_cont,
            "slope_log2_per_decade_RE": sl_re,
            "slope_SE_RE": sl_se,
            "slope_I2_pct": sl_I2,
            "is_sex_locus": gene in SEX_PURGE_LOCI,
        })

    res_df = pd.DataFrame(rows)
    res_df["q_BH"] = bh_fdr(res_df["p_meta"].to_numpy())
    # Sort by absolute meta_z descending (equivalently p_meta ascending)
    res_df["abs_meta_z"] = res_df["meta_z"].abs()
    res_df = res_df.sort_values(["q_BH", "abs_meta_z"], ascending=[True, False]).drop(columns=["abs_meta_z"]).reset_index(drop=True)

    csv_out = OUT_RESULTS / "pan_tissue_v10_meta_analysis.csv"
    res_df.to_csv(csv_out, index=False, float_format="%.6g")
    print(f"Wrote {csv_out} ({len(res_df):,} genes tested in >= 10 cohorts)")

    n_fdr05 = int((res_df["q_BH"] <= 0.05).sum())
    n_fdr01 = int((res_df["q_BH"] <= 0.01).sum())
    n_fdr001 = int((res_df["q_BH"] <= 0.001).sum())
    print(f"Meta-analysis significant genes: q_BH <= 0.05: {n_fdr05:,} | q_BH <= 0.01: {n_fdr01:,} | q_BH <= 0.001: {n_fdr001:,}")

    # Export purged bio/validated_pc1.txt:
    # Strict pan-tissue validated consensus panel:
    #   - NOT in SEX_PURGE_LOCI (SRY and all Y/X-inactivation loci purged)
    #   - q_BH <= 0.05
    #   - Present in >= 20/31 cohorts (>= 8 GEO and >= 10 GTEx)
    #   - Same pooled direction in both GEO and GTEx (geo_theta_RE * gtex_theta_RE > 0)
    #   - Nominal cross-platform replication in both GEO (p < 0.05) and GTEx (p < 0.05)
    valid_panel = res_df[
        (~res_df["is_sex_locus"])
        & (res_df["q_BH"] <= 0.05)
        & (res_df["n_cohorts"] >= 20)
        & (res_df["n_geo"] >= 8)
        & (res_df["n_gtex"] >= 10)
        & (res_df["geo_theta_RE"] * res_df["gtex_theta_RE"] > 0)
        & (res_df["geo_p_meta"] < 0.05)
        & (res_df["gtex_p_meta"] < 0.05)
    ].copy()

    pc1_out = OUT_BIO / "validated_pc1.txt"
    with open(pc1_out, "w", encoding="utf-8") as f:
        f.write("# Pan-Tissue Aging Atlas v10.0 — Empirically Validated Pan-Tissue Consensus Gene Panel (Sex-Locus Purged)\n")
        f.write("# Source: DerSimonian-Laird random-effects meta-analysis across 31 clean cohorts (17 GEO + 14 GTEx v8; n = 6,694 de-confounded samples)\n")
        f.write("# Criteria: q_BH <= 0.05, k >= 20 cohorts (n_geo >= 8, n_gtex >= 10), concordant GEO & GTEx direction with p < 0.05 in both platforms\n")
        f.write("# Explicitly purged sex-confounded loci (0 retained): SRY, RPS4Y1, DDX3Y, UTY, KDM5D, EIF1AY, ZFY, USP9Y, TMSB4Y, NLGN4Y, PRKY, XIST, TSIX\n")
        f.write("gene\tdirection\tmeta_z\tq_BH\tI2_pct\tn_cohorts\tpooled_r_RE\n")
        for _, r in valid_panel.iterrows():
            f.write(f"{r['gene']}\t{r['direction']}\t{r['meta_z']:.4f}\t{r['q_BH']:.4e}\t{r['I2_pct']:.1f}\t{int(r['n_cohorts'])}\t{r['pooled_r_RE']:.4f}\n")
    print(f"Wrote purged {pc1_out} ({len(valid_panel):,} cross-platform validated genes; SRY present: {'SRY' in set(valid_panel['gene'])})")

    # Build JSON summary for manuscript tables
    idx = res_df.set_index("gene")

    def extract_genes(gene_list: List[str]) -> List[Dict]:
        out = []
        for g in gene_list:
            key = "CCN2" if g == "CTGF" else g
            if key in idx.index:
                r = idx.loc[key]
                out.append({
                    "gene": key,
                    "n_cohorts": int(r["n_cohorts"]),
                    "n_geo": int(r["n_geo"]),
                    "n_gtex": int(r["n_gtex"]),
                    "direction": r["direction"],
                    "theta_RE": round(float(r["theta_RE_fisher_z"]), 5),
                    "pooled_r_RE": round(float(r["pooled_r_RE"]), 5),
                    "SE_RE": round(float(r["SE_RE"]), 5),
                    "meta_z": round(float(r["meta_z"]), 3),
                    "p_meta": float(r["p_meta"]),
                    "q_BH": float(r["q_BH"]),
                    "cochran_Q": round(float(r["cochran_Q"]), 2),
                    "I2_pct": round(float(r["I2_pct"]), 1),
                    "n_sig_q05": int(r["n_sig_q05"]),
                    "n_sig_up": int(r["n_sig_up"]),
                    "n_sig_down": int(r["n_sig_down"]),
                    "dir_consistency_all": round(float(r["dir_consistency_all"]), 3),
                    "geo_meta_z": round(float(r["geo_meta_z"]), 3) if np.isfinite(r["geo_meta_z"]) else None,
                    "gtex_meta_z": round(float(r["gtex_meta_z"]), 3) if np.isfinite(r["gtex_meta_z"]) else None,
                    "slope_log2_per_decade_RE": round(float(r["slope_log2_per_decade_RE"]), 4) if np.isfinite(r["slope_log2_per_decade_RE"]) else None,
                })
            else:
                # Check how many cohorts (<10) it appeared in
                sub = all_df[all_df["gene"] == key]
                out.append({
                    "gene": key,
                    "n_cohorts": int(len(sub)),
                    "n_geo": int((sub["source"] == "GEO").sum()),
                    "n_gtex": int((sub["source"] == "GTEx").sum()),
                    "status": "excluded_below_k10_threshold",
                })
        return out

    top25_overall = extract_genes(res_df.head(25)["gene"].tolist())
    top20_cross_platform = extract_genes(valid_panel.head(20)["gene"].tolist())
    key_mito = extract_genes(["ZNF518B", "FITM2", "DLD", "DLAT", "MRPS33", "SLC25A40", "ATP5G3", "ATP5MC3", "ATP5J", "MDH1", "TRMT10C", "COPS5", "LCAT"])
    key_replicated = extract_genes(["CCN2", "CDKN1A", "EFEMP1", "ATF3", "C5AR1", "CXCL10", "ACO1", "TYROBP", "TGFBR3", "HMGA1", "PIK3R1", "FMO2"])

    summary = {
        "version": "10.0",
        "method": "DerSimonian-Laird (1986) random-effects meta-analysis on Fisher's z partial correlations (primary, 31 cohorts) + log2/decade slopes (secondary, 22 continuous cohorts)",
        "n_cohorts": len(COHORTS),
        "n_geo_cohorts": sum(1 for c in COHORTS if c["source"] == "GEO"),
        "n_gtex_tissues": sum(1 for c in COHORTS if c["source"] == "GTEx"),
        "n_samples_deconfounded": sum(c["n"] for c in COHORTS),
        "n_samples_primary_audited": 6818,
        "genes_tested_k_ge_10": int(len(res_df)),
        "genes_q_BH_le_005": n_fdr05,
        "genes_q_BH_le_001": n_fdr01,
        "genes_q_BH_le_0001": n_fdr001,
        "genes_cross_platform_validated_pc1": int(len(valid_panel)),
        "csv_sha256": sha256_file(csv_out),
        "validated_pc1_sha256": sha256_file(pc1_out),
        "cohort_manifest": cohort_manifest,
        "top25_overall": top25_overall,
        "top20_cross_platform": top20_cross_platform,
        "key_mitochondrial_consensus": key_mito,
        "key_replicated_candidates": key_replicated,
        "unsupported_10_audit": extract_genes(UNSUPPORTED_10),
        "legacy_15_supported_audit": extract_genes(LEGACY_15_SUPPORTED),
        "apex_10_audit": extract_genes(APEX_10),
    }

    json_out = OUT_RESULTS / "v10_meta_analysis_summary.json"
    with open(json_out, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"Wrote {json_out}")

    # Print concise top 15 overall + top 15 cross-platform + unsupported 10 audit
    print("\n=== TOP 15 OVERALL (31-COHORT DL RANDOM-EFFECTS) ===")
    for i, r in enumerate(top25_overall[:15], 1):
        print(f"{i:2d}. {r['gene']:10s} k={r['n_cohorts']:2d} ({r['n_geo']:2d}G/{r['n_gtex']:2d}X) dir={r['direction']:4s} r_RE={r['pooled_r_RE']:+.4f} Z={r['meta_z']:+6.2f} q_BH={r['q_BH']:.2e} I2={r['I2_pct']:5.1f}% sig={r['n_sig_q05']:2d} slope/dec={r['slope_log2_per_decade_RE']}")

    print("\n=== TOP 15 CROSS-PLATFORM VALIDATED (GEO p<0.05 & GTEx p<0.05, concordant) ===")
    for i, r in enumerate(top20_cross_platform[:15], 1):
        print(f"{i:2d}. {r['gene']:10s} k={r['n_cohorts']:2d} dir={r['direction']:4s} r_RE={r['pooled_r_RE']:+.4f} Z={r['meta_z']:+6.2f} (GEO={r['geo_meta_z']:+5.2f}, GTEx={r['gtex_meta_z']:+5.2f}) q_BH={r['q_BH']:.2e} I2={r['I2_pct']:5.1f}%")

    print("\n=== UNSUPPORTED 10 LEGACY AUDIT ===")
    for r in summary["unsupported_10_audit"]:
        if "status" in r:
            print(f"  {r['gene']:10s} k={r['n_cohorts']:2d} ({r['n_geo']}G/{r['n_gtex']}X) -> {r['status']}")
        else:
            print(f"  {r['gene']:10s} k={r['n_cohorts']:2d} ({r['n_geo']}G/{r['n_gtex']}X) dir={r['direction']:4s} Z={r['meta_z']:+6.2f} q_BH={r['q_BH']:.3g} I2={r['I2_pct']:5.1f}% sig={r['n_sig_q05']:2d} ({r['n_sig_up']}u/{r['n_sig_down']}d)")

    print("\n=== KEY MITOCHONDRIAL & REPLICATED CANDIDATES ===")
    for r in key_mito + key_replicated:
        if "status" not in r:
            print(f"  {r['gene']:10s} k={r['n_cohorts']:2d} dir={r['direction']:4s} r_RE={r['pooled_r_RE']:+.4f} Z={r['meta_z']:+6.2f} q_BH={r['q_BH']:.2e} I2={r['I2_pct']:5.1f}% sig={r['n_sig_q05']:2d} ({r['n_sig_up']}u/{r['n_sig_down']}d) slope/dec={r['slope_log2_per_decade_RE']}")


if __name__ == "__main__":
    main()
