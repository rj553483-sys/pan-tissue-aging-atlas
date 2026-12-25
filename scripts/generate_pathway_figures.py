#!/usr/bin/env python3
"""Publication figures (300 DPI) for Pan-Tissue Stage 1. Reads only saved result CSVs + locked meta CSV (read-only)."""
from pathlib import Path
import json
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results" / "pathway"
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)
LIBS = ["MSigDB_Hallmark_2020", "Reactome_2022", "GO_Biological_Process_2023"]
LIBLAB = {
    "MSigDB_Hallmark_2020": "MSigDB Hallmark 2020",
    "Reactome_2022": "Reactome 2022",
    "GO_Biological_Process_2023": "GO Biological Process 2023",
}
UP, DN = "#c0392b", "#2471a3"
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

def short(t, n=52):
    t = re.sub(r"\s+R-HSA-\d+$", "", t)
    t = t.replace("Citric Acid (TCA) Cycle And Respiratory Electron Transport", "TCA Cycle & Respiratory Electron Transport")
    t = t[:1] + t[1:].lower() if t.isupper() else t
    return t if len(t) <= n else t[: n - 1] + "…"

def fmtq(q):
    return f"{q:.1e}"

ora = pd.read_csv(RES / "ora_results.csv")
g = pd.read_csv(RES / "gsea_rank_results.csv")
gm = g[g.ranking == "meta_z_DL_31cohort"]

# ======================= FIG 1 =======================
fig, axes = plt.subplots(2, 3, figsize=(21.0, 10.5), layout="constrained")
fig.get_layout_engine().set(w_pad=0.12, h_pad=0.08, wspace=0.06, hspace=0.06)
NTOP = 8
for j, lib in enumerate(LIBS):
    # --- ORA row (strictly sorted by p_fisher_greater)
    ax = axes[0, j]
    items = []
    for q, sgn, col in [("panel698_up", 1, UP), ("panel698_down", -1, DN)]:
        s = (
            ora[(ora["query"] == q) & (ora.library == lib) & ora.tested & (ora.q_BH_within_library <= 0.05)]
            .sort_values(["p_fisher_greater", "term"])
            .head(NTOP)
        )
        for _, r in s.iterrows():
            items.append((r.term, sgn, r.fold_enrichment, r.overlap_k, r.q_BH_within_library, col, q))
    ups = [x for x in items if x[1] > 0]
    dns = [x for x in items if x[1] < 0]
    items = ups + dns
    ys = np.arange(len(items))[::-1]
    for y, (t, sgn, fe, k, qq, col, q) in zip(ys, items):
        ax.scatter(fe, y, s=18 + 9 * k, color=col, alpha=0.85, edgecolor="k", lw=0.4, zorder=3)
    ax.set_yticks(ys)
    ax.set_yticklabels([short(x[0]) for x in items])
    for tick, x in zip(ax.get_yticklabels(), items):
        tick.set_color(x[5])
    xmax = max(x[2] for x in items)
    for y, x in zip(ys, items):
        ax.text(xmax * 1.14, y, f"k={int(x[3])}, q={fmtq(x[4])}", va="center", ha="left", fontsize=6.3, color="0.25")
    ax.set_xlim(0, xmax * 1.72)
    ax.axvline(1, color="0.6", ls="--", lw=0.7)
    ax.set_xlabel("ORA fold enrichment")
    ax.set_title(f"{'ABC'[j]}. {LIBLAB[lib]}\nDescriptive ORA of 698-gene panel", loc="left")
    if len(ups) and len(dns):
        ax.axhline((ys[len(ups) - 1] + ys[len(ups)]) / 2, color="0.8", lw=0.6)

    # --- competitive MWU rank row (strictly sorted by p_MWU_two_sided)
    ax = axes[1, j]
    s = gm[(gm.library == lib) & gm.tested]
    up = s[(s.q_BH_within_library <= 0.05) & (s.rank_z_MWU > 0)].sort_values(["p_MWU_two_sided", "term"]).head(NTOP)
    dn = s[(s.q_BH_within_library <= 0.05) & (s.rank_z_MWU < 0)].sort_values(["p_MWU_two_sided", "term"]).head(NTOP)
    items = [(r.term, r.rank_z_MWU, r.AUC, r.q_BH_within_library, UP) for _, r in up.iterrows()] + [
        (r.term, r.rank_z_MWU, r.AUC, r.q_BH_within_library, DN) for _, r in dn.iterrows()
    ]
    ys = np.arange(len(items))[::-1]
    for y, (t, z, auc, qq, col) in zip(ys, items):
        ax.hlines(y, 0, z, color=col, lw=1.2, alpha=0.6)
        ax.scatter(z, y, s=20 + 60 * abs(auc - 0.5), color=col, edgecolor="k", lw=0.4, zorder=3)
    ax.set_yticks(ys)
    ax.set_yticklabels([short(x[0]) for x in items])
    for tick, x in zip(ax.get_yticklabels(), items):
        tick.set_color(x[4])
    zmin = min(x[1] for x in items)
    zmax = max(x[1] for x in items)
    span = zmax - zmin
    for y, x in zip(ys, items):
        if x[1] >= 0:
            ax.annotate(f"q={fmtq(x[3])}", (x[1], y), xytext=(9, 0), textcoords="offset points",
                        va="center", ha="left", fontsize=6.3, color="0.25", annotation_clip=False)
        else:
            ax.annotate(f"q={fmtq(x[3])}", (x[1], y), xytext=(-9, 0), textcoords="offset points",
                        va="center", ha="right", fontsize=6.3, color="0.25", annotation_clip=False)
    ax.set_xlim(zmin - span * 0.50, zmax + span * 0.36)
    ax.axvline(0, color="0.4", lw=0.7)
    ax.set_xlabel("Competitive MWU rank-sum z on meta_z (31-cohort DL)\n(+ up with age, − down with age)")
    ax.set_title(f"{'DEF'[j]}. {LIBLAB[lib]}\nCompetitive MWU rank enrichment", loc="left")
    if len(up) and len(dn):
        ax.axhline((ys[len(up) - 1] + ys[len(up)]) / 2, color="0.8", lw=0.6)

leg = [
    Line2D([], [], marker="o", ls="", color=UP, label="Up with age (descriptive ORA: 206 up panel genes; competitive MWU rank: z > 0)"),
    Line2D([], [], marker="o", ls="", color=DN, label="Down with age (descriptive ORA: 492 down panel genes; competitive MWU rank: z < 0)"),
]
fig.legend(handles=leg, loc="outside lower center", ncol=2, frameon=False, fontsize=9)
fig.suptitle(
    "Pan-Tissue Aging Atlas v10.1 — Pathway enrichment across Hallmark, Reactome & GO BP (BH-FDR within library; independence-null q; bg 22,746 genes; sets 10–500)",
    fontsize=11.0,
)
fig.savefig(FIG / "fig4_pathway_enrichment_dotplot.png", dpi=300, bbox_inches="tight", pad_inches=0.15)
plt.close(fig)

# ======================= FIG 2 =======================
meta = pd.read_csv(ROOT / "results" / "pan_tissue_v10_meta_analysis.csv")
het = pd.read_csv(RES / "heterogeneity_stratification.csv")
i2r = pd.read_csv(RES / "heterogeneity_set_I2_rank_test.csv")
sig = meta[meta.q_BH <= 0.05]

fig = plt.figure(figsize=(16.2, 11.2))
gs = fig.add_gridspec(2, 3, height_ratios=[1.05, 1.15], width_ratios=[1.0, 1.35, 1.05], hspace=0.68, wspace=0.52)

ax = fig.add_subplot(gs[0, 0])
bins = np.linspace(0, 100, 41)
ax.hist(meta.I2_pct, bins=bins, color="0.8", label=f"All tested genes (n={len(meta):,})")
ax.hist(sig.I2_pct, bins=bins, color="#34495e", alpha=0.8, label=f"BH q ≤ 0.05 (n={len(sig):,})")
ax.axvspan(0, 25, color="#27ae60", alpha=0.12)
ax.axvspan(75, 100, color="#e67e22", alpha=0.15)
nl = int((sig.I2_pct < 25).sum())
nh = int((sig.I2_pct > 75).sum())
ymax = ax.get_ylim()[1]
ax.text(12.5, ymax * 0.95, f"low I²<25%\n{nl} sig. genes", ha="center", va="top", fontsize=7.8, color="#1e8449")
ax.text(87.5, ymax * 0.95, f"high I²>75%\n{nh} sig. genes", ha="center", va="top", fontsize=7.8, color="#b9770e")
ax.set_xlabel("I² (%)")
ax.set_ylabel("genes")
ax.legend(fontsize=7.5, loc="center left")
ax.set_title("A. Heterogeneity of pooled age effects", loc="left")

ax = fig.add_subplot(gs[0, 1])
strata = [
    ("sig_lowI2_lt25_up", "Low I²<25% up"),
    ("sig_lowI2_lt25_down", "Low I²<25% down"),
    ("sig_lowI2_lt25_all", "Low I²<25% all"),
    ("sig_lowI2_lt25_bothplat_all", "Low I²<25% both arms"),
    ("sig_midI2_25to75_all", "Mid I² 25–75% all"),
    ("sig_highI2_gt75_up", "High I²>75% up"),
    ("sig_highI2_gt75_down", "High I²>75% down"),
    ("sig_highI2_gt75_all", "High I²>75% all"),
]
xpos = np.arange(len(strata))
w = 0.26
Ks = []
for i, lib in enumerate(LIBS):
    vals = []
    Ks = []
    for st, _ in strata:
        x = het[(het.stratum == st) & (het.library == lib)]
        vals.append(int((x.tested & (x.q_BH_within_library <= 0.05)).sum()))
        Ks.append(int(x.query_K.iloc[0]))
    ax.bar(xpos + (i - 1) * w, vals, w, label=LIBLAB[lib])
    for xx, v in zip(xpos + (i - 1) * w, vals):
        ax.text(xx, v + 2.0, str(v), ha="center", va="bottom", fontsize=6.2)

tick_labels = [f"{s[1]} (K={K})" for s, K in zip(strata, Ks)]
ax.set_xticks(xpos)
ax.set_xticklabels(tick_labels, fontsize=7.0, rotation=38, ha="right", rotation_mode="anchor")
ax.set_ylim(0, 162)
ax.set_ylabel("gene sets with ORA BH q ≤ 0.05")
ax.legend(fontsize=7.3, loc="upper left")
ax.set_title("B. ORA hits by I² stratum of significant genes\n(low-I² null confounded by low coverage & annotation)", loc="left", fontsize=9.2)

ax = fig.add_subplot(gs[0, 2])
rows = []
for lib in LIBS:
    x = i2r[(i2r.library == lib) & i2r.tested]
    sg = x[x.q_BH_within_library <= 0.05]
    rows.append((lib, int((sg.homogeneity_z_MWU > 0).sum()), int((sg.homogeneity_z_MWU < 0).sum()), len(x)))
yy = np.arange(len(rows))
ax.barh(yy, [r[1] for r in rows], color="#27ae60", label="set members LOWER I² than background")
ax.barh(yy, [-r[2] for r in rows], color="#e67e22", label="set members HIGHER I² than background")
for y, r in zip(yy, rows):
    ax.text(r[1] + 3, y, str(r[1]), va="center", fontsize=7.5)
    ax.text(-r[2] - 3, y, str(r[2]), va="center", ha="right", fontsize=7.5)
ax.set_yticks(yy)
ax.set_yticklabels([f"{LIBLAB[r[0]]}\n({r[3]} sets)" for r in rows], fontsize=7.5)
ax.set_xlim(-280, 95)
ax.axvline(0, color="k", lw=0.6)
ax.set_xlabel("sets with BH q ≤ 0.05 (competitive MWU on −I²)")
ax.legend(fontsize=6.8, loc="lower left")
ax.set_title("C. Are pathway members more or less heterogeneous?", loc="left")

# bottom: top ORA terms in high-I2 up / high-I2 down / low-I2 all (strictly p-sorted)
gs_bot = gs[1, :].subgridspec(1, 3, wspace=1.75)
panels = [
    ("sig_highI2_gt75_up", "D. High-I² significant genes, up with age", UP),
    ("sig_highI2_gt75_down", "E. High-I² significant genes, down with age", DN),
    ("sig_lowI2_lt25_all", "F. Low-I² significant genes (all directions)", "#1e8449"),
]
for j, (st, title, col) in enumerate(panels):
    ax = fig.add_subplot(gs_bot[0, j])
    items = []
    for lib in LIBS:
        x = het[(het.stratum == st) & (het.library == lib) & het.tested].sort_values(["p_fisher_greater", "term"]).head(5)
        for _, r in x.iterrows():
            items.append((lib, r.term, r.fold_enrichment, r.overlap_k, r.q_BH_within_library))
    ys = np.arange(len(items))[::-1]
    K = int(het[het.stratum == st].query_K.iloc[0])
    for y, (lib, t, fe, k, qq) in zip(ys, items):
        sigflag = qq <= 0.05
        ax.scatter(fe, y, s=20 + 10 * k, color=col if sigflag else "0.75", edgecolor="k", lw=0.4, zorder=3)
    ax.set_yticks(ys)
    ax.set_yticklabels(
        [f"[{ {'MSigDB_Hallmark_2020':'H','Reactome_2022':'R','GO_Biological_Process_2023':'GO'}[x[0]] }] {short(x[1], 38)}" for x in items],
        fontsize=6.9,
    )
    femax = max(max(x[2] for x in items), 1.5)
    for y, x in zip(ys, items):
        ax.text(femax * 1.16, y, f"k={int(x[3])}, q={fmtq(x[4])}", va="center", ha="left", fontsize=6.3, color="0.25" if x[4] <= 0.05 else "0.5")
    ax.set_xlim(0, femax * 1.95)
    ax.axvline(1, color="0.6", ls="--", lw=0.7)
    ax.set_xlabel("ORA fold enrichment")
    ax.set_title(f"{title} (K={K})\ntop 5 terms per library; grey = BH q > 0.05", loc="left", fontsize=8.8)

fig.suptitle("Pan-Tissue Aging Atlas v10.1 — I² heterogeneity stratification of pathway enrichment", fontsize=11.5, y=0.985)
fig.savefig(FIG / "fig5_heterogeneity_I2_stratification.png", dpi=300, bbox_inches="tight", pad_inches=0.15)
plt.close(fig)

# ======================= FIG 3 =======================
perm = pd.read_csv(RES / "permutation_negative_controls.csv")
setp = pd.read_csv(RES / "permutation_set_level_pvalues.csv")
loco = pd.read_csv(RES / "loco_platform_stability.csv")
xp = pd.read_csv(RES / "cross_platform_rank_replication.csv")
fig, axes = plt.subplots(2, 2, figsize=(14.2, 10.6))

ax = axes[0, 0]
libcol = {"MSigDB_Hallmark_2020": "#8e44ad", "Reactome_2022": "#16a085", "GO_Biological_Process_2023": "#d35400"}
for lib in LIBS:
    a = perm[(perm.null_type == "rank_MWU_permuted_meta_z") & (perm.library == lib)].max_abs_stat
    ax.hist(a, bins=30, histtype="stepfilled", alpha=0.45, color=libcol[lib], label=f"{LIBLAB[lib]} null max |z| (max {a.max():.2f})")
    obs = setp[setp.library == lib].observed_rank_z.abs().max()
    ax.axvline(obs, color=libcol[lib], lw=1.8, ls="-")
    k = LIBS.index(lib)
    ax.annotate(
        f"obs {obs:.2f}",
        (obs, 0),
        xytext=(obs + (-0.15 if k != 1 else 0.15), 0.62 - 0.1 * k),
        textcoords=("data", "axes fraction"),
        color=libcol[lib],
        fontsize=7.5,
        ha="right" if k != 1 else "left",
        rotation=90,
        va="center",
    )
ax.set_xlabel("max |MWU rank z| across sets in library")
ax.set_ylabel("permutations (of 1,000)")
ax.set_title("A. Rank enrichment: independence-null max |z| vs observed", loc="left")
ax.legend(fontsize=7, loc="center", bbox_to_anchor=(0.42, 0.55))

ax = axes[0, 1]
combos = [
    ("ORA_panel698_up", "ORA up\n(K=206)"),
    ("ORA_panel698_down", "ORA down\n(K=492)"),
    ("rank_MWU_permuted_meta_z", "Rank MWU\n(meta_z labels)"),
]
chk = json.load(open(RES / "stage1_verification_checks.json"))["negative_controls"]["by_null"]
w = 0.26
for i, lib in enumerate(LIBS):
    xs = np.arange(len(combos)) + (i - 1) * w
    nullmax = [chk[f"{c}|{lib}"]["null_max"] for c, _ in combos]
    obs = [chk[f"{c}|{lib}"]["observed_sets_q_le_0.05"] for c, _ in combos]
    ax.bar(xs - w * 0.0, nullmax, w * 0.45, color=libcol[lib], alpha=0.35)
    ax.bar(xs + w * 0.45, obs, w * 0.45, color=libcol[lib])
    for xx, v in zip(xs - w * 0.0, nullmax):
        ax.text(xx, v + 8, str(v), ha="center", fontsize=6.5)
    for xx, v in zip(xs + w * 0.45, obs):
        ax.text(xx, v + 8, str(v), ha="center", fontsize=6.5, fontweight="bold")
ax.set_xticks(np.arange(len(combos)) + w * 0.22)
ax.set_xticklabels([c[1] for c in combos])
ax.set_ylabel("gene sets with BH q ≤ 0.05")
handles = [plt.Rectangle((0, 0), 1, 1, color=libcol[l]) for l in LIBS]
ax.legend(
    handles + [plt.Rectangle((0, 0), 1, 1, color="0.5", alpha=0.35), plt.Rectangle((0, 0), 1, 1, color="0.5")],
    [LIBLAB[l] for l in LIBS] + ["independence-null max over 1,000 perms (light)", "observed (solid)"],
    fontsize=6.8,
    loc="upper left",
)
ax.set_ylim(0, 1100)
ax.set_title("B. Observed vs independence-null max count of BH-significant sets", loc="left")

ax = axes[1, 0]
L = loco[loco.analysis == "LOCO"]
cohorts = list(dict.fromkeys(L.left_out))
mk = {"MSigDB_Hallmark_2020": "o", "Reactome_2022": "s", "GO_Biological_Process_2023": "^"}
for lib in LIBS:
    s = L[L.library == lib].set_index("left_out").loc[cohorts]
    ax.plot(range(len(cohorts)), s.retention_fraction, marker=mk[lib], ms=4, lw=0.9, color=libcol[lib], label=f"{LIBLAB[lib]} retention")
ax.set_xticks(range(len(cohorts)))
ax.set_xticklabels(cohorts, rotation=90, fontsize=6)
ax.set_ylabel("fraction of full-analysis BH q ≤ 0.05 sets\nretained (q ≤ 0.05, same sign) after leaving cohort out")
ax.set_ylim(0.5, 1.02)
src = L[L.library == LIBS[0]].set_index("left_out").loc[cohorts].source
for i, sr in enumerate(src):
    if sr == "GTEx" and (i == 0 or src.iloc[i - 1] != "GTEx"):
        ax.axvline(i - 0.5, color="0.6", ls=":")
        ax.text(i - 0.4, 0.52, "GTEx v8 RNA-seq →", fontsize=6.5, color="0.4")
        ax.text(i - 0.6, 0.52, "← GEO (mixed)", fontsize=6.5, color="0.4", ha="right")
ax.legend(fontsize=7, loc="lower left")
ax.set_title("C. Leave-one-cohort-out stability (31 cohorts re-pooled by DerSimonian–Laird)", loc="left")

ax = axes[1, 1]
for lib in LIBS:
    s = xp[xp.library == lib]
    ax.scatter(
        s.geo_rank_z,
        s.gtex_rank_z,
        s=5 if lib != LIBS[0] else 22,
        alpha=0.35 if lib != LIBS[0] else 0.9,
        color=libcol[lib],
        label=LIBLAB[lib],
        edgecolor="none",
    )
lim = 17
ax.plot([-lim, lim], [-lim, lim], color="0.6", lw=0.7, ls="--")
ax.axhline(0, color="0.85", lw=0.6)
ax.axvline(0, color="0.85", lw=0.6)
ax.set_xlim(-lim, lim)
ax.set_ylim(-lim, lim)
for t, dx, dy in [
    ("Oxidative Phosphorylation", 0.4, -1.2),
    ("Interferon Gamma Response", -8.5, 0.8),
    ("TNF-alpha Signaling via NF-kB", -4.5, -3.5),
]:
    r = xp[(xp.library == "MSigDB_Hallmark_2020") & (xp.term == t)].iloc[0]
    ax.annotate(
        t,
        (r.geo_rank_z, r.gtex_rank_z),
        (r.geo_rank_z + dx, r.gtex_rank_z + dy),
        fontsize=6.8,
        arrowprops=dict(arrowstyle="-", lw=0.5, color="0.3"),
    )
rho = {
    lib: loco[(loco.analysis == "cross_platform_GEO_vs_GTEx") & (loco.library == lib)].spearman_set_rank_z_vs_full.iloc[0]
    for lib in LIBS
}
txt = "Spearman ρ (set rank z, GEO vs GTEx):\n" + "\n".join(f"  {LIBLAB[l]}: {rho[l]:.3f}" for l in LIBS)
txt += "\nFull-analysis sig. sets at q≤0.05, same sign,\nin BOTH arms (concordance): 728 / 1,517"
ax.text(0.02, 0.98, txt, transform=ax.transAxes, va="top", fontsize=7.0)
ax.set_xlabel("GEO (17 cohorts: 12 microarray, 5 RNA-seq) rank z")
ax.set_ylabel("GTEx v8 (RNA-seq, 14 tissues) rank z")
ax.legend(fontsize=7, loc="lower right")
ax.set_title("D. Cross-platform concordance of pathway rank enrichment", loc="left")

fig.suptitle(
    "Pan-Tissue Aging Atlas v10.1 — 1,000-permutation independence-null controls and LOCO / cross-platform concordance",
    fontsize=11.2,
    y=0.995,
)
fig.tight_layout(rect=(0, 0, 1, 0.975), h_pad=3, w_pad=2.5)
fig.savefig(FIG / "fig6_permutation_loco_concordance.png", dpi=300)
plt.close(fig)
print("figures written")
