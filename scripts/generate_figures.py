#!/usr/bin/env python3
"""
Generate ground-truth publication figures for Pan-Tissue Aging Atlas v10.0.
Every plotted value is read directly from:
  - results/pan_tissue_v10_meta_analysis.csv (22,746 genes, k >= 10 cohorts)
  - results/v10_meta_analysis_summary.json (31 cohorts: 17 GEO + 14 GTEx v8)
  - bio/validated_pc1.txt (698 cross-platform validated genes, SRY purged)
Zero fabrication or synthetic data.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
CSV_PATH = ROOT / "results" / "pan_tissue_v10_meta_analysis.csv"
SUMMARY_PATH = ROOT / "results" / "v10_meta_analysis_summary.json"
PC1_PATH = ROOT / "bio" / "validated_pc1.txt"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 200,
})


def load_data():
    validated = set()
    for line in PC1_PATH.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#") or s.startswith("gene	"):
            continue
        validated.add(s.split("	")[0].strip())
    rows = []
    with CSV_PATH.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append(r)
    summary = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"))
    return rows, summary, validated


def make_fig1_volcano(rows, validated):
    genes, theta, neglogp, qbh, is_val = [], [], [], [], []
    for r in rows:
        try:
            t = float(r["theta_RE_fisher_z"])
            p = float(r["p_meta"])
            q = float(r["q_BH"])
        except (ValueError, KeyError):
            continue
        genes.append(r["gene"])
        theta.append(t)
        neglogp.append(-math.log10(max(p, 1e-300)))
        qbh.append(q)
        is_val.append(r["gene"] in validated)

    theta = np.array(theta)
    neglogp = np.array(neglogp)
    qbh = np.array(qbh)
    is_val = np.array(is_val)

    sig = qbh <= 0.05
    ns = ~sig
    sig_only = sig & (~is_val)

    fig, ax = plt.subplots(figsize=(8.2, 5.4))
    ax.scatter(theta[ns], neglogp[ns], s=5, alpha=0.25, color="#9aa0a6", rasterized=True, label=f"q_BH > 0.05 (n = {ns.sum():,})")
    ax.scatter(theta[sig_only], neglogp[sig_only], s=9, alpha=0.55, color="#1f77b4", rasterized=True, label=f"q_BH <= 0.05 only (n = {sig_only.sum():,})")
    ax.scatter(theta[is_val], neglogp[is_val], s=14, alpha=0.85, color="#d62728", edgecolors="none", rasterized=True, label=f"Cross-platform validated panel (n = {is_val.sum():,})")

    ax.axvline(0.0, color="#444444", lw=0.8, ls="--", alpha=0.6)

    # Annotate top 10 genes by -log10(p_meta) with explicit de-collided positions
    top_idx = np.argsort(neglogp)[::-1][:10]
    custom_pos = {
        "ZNF518B": (-0.24, 17.6, "left"),
        "PFN1P2": (0.175, 17.8, "left"),
        "RP11-817I4.1": (0.175, 16.0, "left"),
        "RP11-20I20.4": (0.045, 15.6, "right"),
        "RP11-950C14.7": (0.045, 14.3, "right"),
        "RGS1": (0.235, 14.4, "left"),
        "TRIM73": (0.235, 13.3, "left"),
        "ZDHHC4": (-0.195, 13.6, "right"),
        "RP11-403A3.2": (0.235, 12.1, "left"),
        "AC000120.7": (0.055, 11.6, "right"),
    }
    for rank, idx in enumerate(top_idx):
        gname = genes[idx]
        if gname in custom_pos:
            tx, ty, ha = custom_pos[gname]
        else:
            dx = 0.015 if theta[idx] >= 0 else -0.015
            tx, ty, ha = theta[idx] + dx, neglogp[idx] + (rank % 3 - 1) * 0.6, ("left" if theta[idx] >= 0 else "right")
        ax.annotate(
            gname,
            xy=(theta[idx], neglogp[idx]),
            xytext=(tx, ty),
            fontsize=7.6,
            fontweight="bold",
            ha=ha,
            va="center",
            arrowprops=dict(arrowstyle="-", lw=0.6, color="#555555", alpha=0.75),
        )

    ax.set_ylim(-0.3, 22.8)
    ax.set_xlabel("DerSimonian-Laird Pooled Fisher's z (Age Partial Correlation)")
    ax.set_ylabel("-log10(p_meta)")
    ax.set_title("Pan-Tissue Aging Atlas v10.1: Random-Effects Meta-Analysis (22,746 Genes, 31 Cohorts)")
    ax.legend(frameon=True, facecolor="white", framealpha=0.88, edgecolor="none", loc="upper left", fontsize=8.3)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_volcano_random_effects.png", dpi=220, bbox_inches="tight", pad_inches=0.12)
    fig.savefig(FIG_DIR / "fig1_volcano_random_effects.svg", bbox_inches="tight", pad_inches=0.12)
    plt.close(fig)


def make_fig2_cohorts(summary):
    cohorts = sorted(summary["cohort_manifest"], key=lambda c: c["n"])
    labels = [f"{c['cohort']} ({c['tissue']})" for c in cohorts]
    counts = [c["n"] for c in cohorts]
    colors = ["#2b6cb0" if c["source"] == "GTEx" else "#2f855a" for c in cohorts]

    fig, ax = plt.subplots(figsize=(9.2, 8.2))
    y = np.arange(len(cohorts))
    ax.barh(y, counts, color=colors, height=0.74, alpha=0.9)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.8)
    ax.set_xlabel("Deconfounded Sample Count (n)")
    ax.set_title(
        f"Cohort Sample Architecture: {summary['n_cohorts']} Cohorts\n"
        f"({summary['n_geo_cohorts']} GEO + {summary['n_gtex_tissues']} GTEx v8; "
        f"Total n = {summary['n_samples_deconfounded']:,})",
        fontsize=10.5,
        pad=8,
    )
    for i, v in enumerate(counts):
        ax.text(v + 6, i, str(v), va="center", fontsize=7.2, color="#222222")

    from matplotlib.patches import Patch
    ax.legend(
        handles=[
            Patch(color="#2b6cb0", label=f"GTEx v8 ({summary['n_gtex_tissues']} tissues)"),
            Patch(color="#2f855a", label=f"GEO ({summary['n_geo_cohorts']} cohorts)"),
        ],
        frameon=False,
        loc="lower right",
    )
    ax.set_xlim(0, max(counts) * 1.17)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_cohort_sample_architecture.png", dpi=220, bbox_inches="tight", pad_inches=0.14)
    fig.savefig(FIG_DIR / "fig2_cohort_sample_architecture.svg", bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)


def make_fig3_concordance(rows, validated):
    geo_z, gtex_z, is_val = [], [], []
    for r in rows:
        g1 = r.get("geo_theta_RE", "")
        g2 = r.get("gtex_theta_RE", "")
        if not g1 or not g2:
            continue
        try:
            v1, v2 = float(g1), float(g2)
        except ValueError:
            continue
        if math.isnan(v1) or math.isnan(v2):
            continue
        geo_z.append(v1)
        gtex_z.append(v2)
        is_val.append(r["gene"] in validated)

    geo_z = np.array(geo_z)
    gtex_z = np.array(gtex_z)
    is_val = np.array(is_val)
    r_all = float(np.corrcoef(geo_z, gtex_z)[0, 1])
    r_val = float(np.corrcoef(geo_z[is_val], gtex_z[is_val])[0, 1])

    fig, ax = plt.subplots(figsize=(6.8, 6.2))
    ax.scatter(geo_z[~is_val], gtex_z[~is_val], s=5, alpha=0.18, color="#8c96a0", rasterized=True, label=f"All paired genes (n = {len(geo_z):,}, r = {r_all:.3f})")
    ax.scatter(geo_z[is_val], gtex_z[is_val], s=14, alpha=0.82, color="#d62728", rasterized=True, label=f"Validated consensus panel (n = {is_val.sum():,}, r = {r_val:.3f})")
    ax.axhline(0, color="#444444", lw=0.8, ls="--", alpha=0.6)
    ax.axvline(0, color="#444444", lw=0.8, ls="--", alpha=0.6)
    lim = max(np.percentile(np.abs(geo_z), 99.8), np.percentile(np.abs(gtex_z), 99.8)) * 1.15
    ax.plot([-lim, lim], [-lim, lim], color="#222222", lw=0.8, ls=":", alpha=0.5, label="Identity (y = x)")
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel("GEO Pooled Fisher's z (17 Cohorts)")
    ax.set_ylabel("GTEx v8 Pooled Fisher's z (14 Tissues)")
    ax.set_title("Cross-Platform Concordance: GEO vs. GTEx v8 Random-Effects Estimates")
    ax.legend(frameon=False, loc="upper left", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_cross_platform_concordance.png", dpi=220)
    fig.savefig(FIG_DIR / "fig3_cross_platform_concordance.svg")
    plt.close(fig)
    print(f"Concordance computed: n_paired={len(geo_z)}, r_all={r_all:.4f}, n_val={is_val.sum()}, r_val={r_val:.4f}")


def main():
    rows, summary, validated = load_data()
    make_fig1_volcano(rows, validated)
    make_fig2_cohorts(summary)
    make_fig3_concordance(rows, validated)
    print("Generated 3 PNG+SVG figures in", FIG_DIR)


if __name__ == "__main__":
    main()
