#!/usr/bin/env python3
"""
Pan-Tissue Aging Atlas v10.0 - Round 1 downstream systems-biology simulation (Agent 1, Simulator).

READ-ONLY inputs:
  /workspace/polish-sweep/pan-tissue-aging-atlas/results/pan_tissue_v10_meta_analysis.csv  (22,746 genes)
  /workspace/polish-sweep/pan-tissue-aging-atlas/bio/validated_pc1.txt                    (698 concordant genes)
  /workspace/peer-benchmark/12-aging-work/results/*_gene_level_DE.csv  (31 cohort DE tables; SHA-256 verified
        against the cohort_manifest in results/v10_meta_analysis_summary.json) - used only for LOCO.
  genesets/*.gmt downloaded from Enrichr public endpoint (provenance in genesets/provenance.json).

Outputs -> /workspace/sim-audit/pan-tissue/{results,figures}
Run: /workspace/jar3-venv/bin/python run_pathway_analysis.py
"""
from __future__ import annotations
import hashlib, json, math, os, time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SEED = 20261224
N_PERM = 1000
ROOT = Path("/workspace/sim-audit/pan-tissue")
GS_DIR = ROOT / "genesets"
RES = ROOT / "results"
FIG = ROOT / "figures"
LOCKED = Path("/workspace/polish-sweep/pan-tissue-aging-atlas")
COHORT_DIR = Path("/workspace/peer-benchmark/12-aging-work/results")
for p in (RES, FIG):
    p.mkdir(parents=True, exist_ok=True)

LIBRARIES = ["MSigDB_Hallmark_2020", "Reactome_2022", "GO_Biological_Process_2023"]
MIN_SET, MAX_SET = 10, 500   # background-restricted set size window
FDR = 0.05

def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for c in iter(lambda: f.read(1 << 16), b""):
            h.update(c)
    return h.hexdigest()

def bh(p):
    p = np.asarray(p, float)
    n = p.size
    if n == 0:
        return p
    order = np.argsort(p, kind="mergesort")
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0, 1)
    out = np.empty_like(q)
    out[order] = q
    return out

# ---------------------------------------------------------------- inputs
meta_csv = LOCKED / "results/pan_tissue_v10_meta_analysis.csv"
panel_txt = LOCKED / "bio/validated_pc1.txt"
summary_json = LOCKED / "results/v10_meta_analysis_summary.json"
input_hashes = {str(p): sha256(p) for p in (meta_csv, panel_txt, summary_json)}
assert input_hashes[str(meta_csv)] == "e4dc141bbda1f2c60b7d2f89e48ce167c7ad56684b46243e3be2e6c1a19cbad7"
assert input_hashes[str(panel_txt)] == "00a26b1960ce011b13cbe81f4b4f888dc9181dad17679923d5b3ff7f531443e0"

df = pd.read_csv(meta_csv)
df["gene"] = df["gene"].astype(str).str.strip().str.upper()
assert df.gene.nunique() == len(df) == 22746
panel = pd.read_csv(panel_txt, sep="\t", comment="#")
panel["gene"] = panel["gene"].str.strip().str.upper()
assert len(panel) == 698 and panel.gene.isin(df.gene).all()

genes = df.gene.to_numpy()
gidx = {g: i for i, g in enumerate(genes)}
N = len(genes)
meta_z = df.meta_z.to_numpy(float)
theta = df.theta_RE_fisher_z.to_numpy(float)
I2 = df.I2_pct.to_numpy(float)
qbh = df.q_BH.to_numpy(float)

# ---------------------------------------------------------------- gene sets
def load_gmt(path):
    gs = {}
    dup = 0
    with open(path) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            name = parts[0].strip()
            g = {x.strip().upper() for x in parts[2:] if x.strip()}
            if name in gs:
                dup += 1
                gs[name] |= g
            else:
                gs[name] = g
    return gs, dup

prov = json.load(open(GS_DIR / "provenance.json"))
lib_sets = {}
lib_info = {}
for lib in LIBRARIES:
    path = GS_DIR / f"{lib}.gmt"
    h = sha256(path)
    assert h == prov[lib]["sha256"], f"GMT hash mismatch {lib}"
    gs, dup = load_gmt(path)
    kept = {}
    dropped_small = dropped_large = 0
    for name, g in gs.items():
        gb = sorted(gidx[x] for x in g if x in gidx)
        if len(gb) < MIN_SET:
            dropped_small += 1
            continue
        if len(gb) > MAX_SET:
            dropped_large += 1
            continue
        kept[name] = np.array(gb, dtype=int)
    lib_sets[lib] = kept
    lib_info[lib] = {"gmt_sets_parsed": len(gs), "duplicate_names_merged": dup,
                     "sets_tested": len(kept), "dropped_lt_min": dropped_small,
                     "dropped_gt_max": dropped_large, "min_set": MIN_SET, "max_set": MAX_SET,
                     "sha256": h}

# membership matrices (sets x genes), float32 for BLAS
M = {}
set_sizes = {}
set_names = {}
for lib in LIBRARIES:
    names = list(lib_sets[lib].keys())
    mat = np.zeros((len(names), N), dtype=np.float32)
    for i, nm in enumerate(names):
        mat[i, lib_sets[lib][nm]] = 1.0
    M[lib] = mat
    set_sizes[lib] = mat.sum(1).astype(int)
    set_names[lib] = names

# ---------------------------------------------------------------- ORA
def ora(query_mask, universe_mask=None):
    """One-sided Fisher exact (hypergeometric) over-representation.
    Background = universe_mask (default all 22,746 tested genes)."""
    if universe_mask is None:
        universe_mask = np.ones(N, bool)
    rows = []
    Nu = int(universe_mask.sum())
    q = query_mask & universe_mask
    K = int(q.sum())
    for lib in LIBRARIES:
        names = set_names[lib]
        mat = M[lib][:, universe_mask]
        n = mat.sum(1).astype(int)
        k = (mat @ q[universe_mask].astype(np.float32)).astype(int)
        valid = (n >= MIN_SET) & (n <= MAX_SET)
        p = np.ones(len(names))
        for i in np.where(valid)[0]:
            p[i] = stats.hypergeom.sf(k[i] - 1, Nu, n[i], K) if k[i] > 0 else 1.0
        qq = np.ones(len(names))
        qq[valid] = bh(p[valid])
        for i, nm in enumerate(names):
            exp = K * n[i] / Nu if Nu else np.nan
            rows.append({"library": lib, "term": nm, "background_N": Nu, "query_K": K,
                         "set_size_in_background": int(n[i]), "overlap_k": int(k[i]),
                         "expected": exp, "fold_enrichment": (k[i] / exp) if exp > 0 else np.nan,
                         "p_fisher_greater": p[i], "q_BH_within_library": qq[i],
                         "tested": bool(valid[i])})
    out = pd.DataFrame(rows)
    # overlap genes
    ov = []
    for _, r in out.iterrows():
        if r.overlap_k > 0 and r.q_BH_within_library <= 0.25 and r.tested:
            idx = lib_sets[r.library][r.term]
            ov.append(" ".join(genes[idx[q[idx]]]))
        else:
            ov.append("")
    out["overlap_genes"] = ov
    return out

in_panel = np.isin(genes, panel.gene.to_numpy())
panel_dir = dict(zip(panel.gene, panel.direction))
pdir = np.array([panel_dir.get(g, "") for g in genes])
panel_up = in_panel & (pdir == "up")
panel_down = in_panel & (pdir == "down")

ora_frames = []
for label, mask in [("panel698_up", panel_up), ("panel698_down", panel_down), ("panel698_all", in_panel)]:
    o = ora(mask)
    o.insert(0, "query", label)
    ora_frames.append(o)
ora_df = pd.concat(ora_frames, ignore_index=True)
ora_df.to_csv(RES / "ora_results.csv", index=False)

# ---------------------------------------------------------------- rank-based enrichment (Mann-Whitney U)
def rank_scores(stat, universe_mask=None):
    """Return per-library DataFrame with MWU rank-sum z (tie-corrected, no continuity correction),
    two-sided p, BH q, AUC. Positive z = set members shifted toward higher stat (up with age)."""
    if universe_mask is None:
        universe_mask = np.isfinite(stat)
    universe_mask = universe_mask & np.isfinite(stat)
    idx_u = np.where(universe_mask)[0]
    s = stat[idx_u]
    Nu = s.size
    r = stats.rankdata(s, method="average")
    _, counts = np.unique(s, return_counts=True)
    tie_term = np.sum(counts.astype(float) ** 3 - counts)
    rows = []
    for lib in LIBRARIES:
        mat = M[lib][:, idx_u]
        n1 = mat.sum(1).astype(int)
        n2 = Nu - n1
        R1 = mat @ r.astype(np.float32)
        R1 = R1.astype(float)
        U = R1 - n1 * (n1 + 1) / 2.0
        mu = n1 * n2 / 2.0
        var = (n1 * n2 / 12.0) * ((Nu + 1) - tie_term / (Nu * (Nu - 1.0)))
        with np.errstate(invalid="ignore", divide="ignore"):
            z = (U - mu) / np.sqrt(var)
        p = 2 * stats.norm.sf(np.abs(z))
        valid = (n1 >= MIN_SET) & (n1 <= MAX_SET)
        q = np.ones(len(n1))
        q[valid] = bh(p[valid])
        p_out = np.where(valid, p, np.nan)
        for i, nm in enumerate(set_names[lib]):
            rows.append({"library": lib, "term": nm, "n_set_in_universe": int(n1[i]),
                         "universe_N": int(Nu), "U": U[i], "rank_z_MWU": z[i],
                         "AUC": U[i] / (n1[i] * n2[i]) if n1[i] > 0 and n2[i] > 0 else np.nan,
                         "direction": "up_with_age" if z[i] > 0 else "down_with_age",
                         "p_MWU_two_sided": p_out[i], "q_BH_within_library": q[i] if valid[i] else np.nan,
                         "tested": bool(valid[i])})
    return pd.DataFrame(rows)

# verify vectorized MWU against scipy on Hallmark sets
_chk = rank_scores(meta_z)
_maxdiff = 0.0
for i, nm in enumerate(set_names["MSigDB_Hallmark_2020"]):
    idx = lib_sets["MSigDB_Hallmark_2020"][nm]
    rest = np.setdiff1d(np.arange(N), idx)
    res = stats.mannwhitneyu(meta_z[idx], meta_z[rest], alternative="two-sided", method="asymptotic", use_continuity=False)
    mine = _chk[(_chk.library == "MSigDB_Hallmark_2020") & (_chk.term == nm)].p_MWU_two_sided.iloc[0]
    _maxdiff = max(_maxdiff, abs(res.pvalue - mine) / max(res.pvalue, 1e-300))
mwu_check_rel = float(_maxdiff)

gsea = rank_scores(meta_z)
gsea.insert(0, "ranking", "meta_z_DL_31cohort")
gsea_theta = rank_scores(theta)
gsea_theta.insert(0, "ranking", "theta_RE_fisher_z_effect_size")
geo_z = df.geo_meta_z.to_numpy(float)
gtex_z = df.gtex_meta_z.to_numpy(float)
g_geo = rank_scores(geo_z)
g_geo.insert(0, "ranking", "geo_meta_z_17cohort")
g_gtex = rank_scores(gtex_z)
g_gtex.insert(0, "ranking", "gtex_meta_z_14tissue")
gsea_all = pd.concat([gsea, gsea_theta, g_geo, g_gtex], ignore_index=True)
gsea_all.to_csv(RES / "gsea_rank_results.csv", index=False)

# ---------------------------------------------------------------- heterogeneity stratification
sig = qbh <= FDR
both_plat = (df.n_geo.to_numpy() >= 2) & (df.n_gtex.to_numpy() >= 2)
strata = {
    "sig_lowI2_lt25_up": sig & (I2 < 25) & (meta_z > 0),
    "sig_lowI2_lt25_down": sig & (I2 < 25) & (meta_z < 0),
    "sig_lowI2_lt25_all": sig & (I2 < 25),
    "sig_highI2_gt75_up": sig & (I2 > 75) & (meta_z > 0),
    "sig_highI2_gt75_down": sig & (I2 > 75) & (meta_z < 0),
    "sig_highI2_gt75_all": sig & (I2 > 75),
    # sensitivity: low-I2 core restricted to genes measured on BOTH platforms (>=2 cohorts each)
    "sig_lowI2_lt25_bothplat_all": sig & (I2 < 25) & both_plat,
    "sig_midI2_25to75_all": sig & (I2 >= 25) & (I2 <= 75),
    "panel698_lowI2_lt25": in_panel & (I2 < 25),
    "panel698_highI2_gt75": in_panel & (I2 > 75),
}
het_frames = []
for label, mask in strata.items():
    o = ora(mask)
    o.insert(0, "stratum", label)
    het_frames.append(o)
het_ora = pd.concat(het_frames, ignore_index=True)
het_ora.insert(0, "analysis", "ORA_stratum")

# competitive rank test on I2 itself: are set members more homogeneous (lower I2) than other genes?
def rank_I2():
    r = rank_scores(-I2)  # positive z => set members have LOWER I2 (more homogeneous)
    r = r.rename(columns={"rank_z_MWU": "homogeneity_z_MWU", "direction": "shift"})
    r["shift"] = np.where(r.homogeneity_z_MWU > 0, "lower_I2_than_background", "higher_I2_than_background")
    return r
i2rank = rank_I2()
i2rank.insert(0, "analysis", "rank_MWU_on_neg_I2_all22746")

# per-set descriptive I2 summaries
desc = []
for lib in LIBRARIES:
    for nm in set_names[lib]:
        idx = lib_sets[lib][nm]
        s_idx = idx[sig[idx]]
        desc.append({"library": lib, "term": nm, "n_set": len(idx),
                     "median_I2_set": float(np.median(I2[idx])),
                     "n_sig_members": int(len(s_idx)),
                     "n_sig_members_I2_lt25": int(np.sum(I2[s_idx] < 25)),
                     "n_sig_members_I2_gt75": int(np.sum(I2[s_idx] > 75)),
                     "median_I2_sig_members": float(np.median(I2[s_idx])) if len(s_idx) else np.nan,
                     "n_panel_members": int(np.sum(in_panel[idx]))})
desc = pd.DataFrame(desc)
desc.insert(0, "analysis", "set_I2_descriptive")

# gene-level stratum table
gene_strata = df.loc[sig | in_panel, ["gene", "direction", "meta_z", "q_BH", "I2_pct", "n_cohorts", "n_geo", "n_gtex", "is_sex_locus"]].copy()
gene_strata["in_panel698"] = in_panel[sig | in_panel]
gene_strata["I2_class"] = np.where(gene_strata.I2_pct < 25, "low_I2_lt25", np.where(gene_strata.I2_pct > 75, "high_I2_gt75", "mid_I2_25to75"))
gene_strata.insert(0, "analysis", "gene_level_strata")

with open(RES / "heterogeneity_stratification.csv", "w") as f:
    het_ora.to_csv(f, index=False)
het_ora2 = het_ora  # alias
i2rank.to_csv(RES / "heterogeneity_set_I2_rank_test.csv", index=False)
desc.to_csv(RES / "heterogeneity_set_descriptives.csv", index=False)
gene_strata.to_csv(RES / "heterogeneity_gene_strata.csv", index=False)

# ---------------------------------------------------------------- negative controls (gene-label permutations)
rng = np.random.default_rng(SEED)
panel_n_up, panel_n_down = int(panel_up.sum()), int(panel_down.sum())

def hyper_sf_table(K, n_arr):
    """Exact one-sided hypergeometric upper tail P(X >= k) for each set size n and overlap k=0..K,
    computed by the pmf recurrence (validated against scipy.stats.hypergeom.sf)."""
    tab = np.ones((len(n_arr), K + 1))
    for i, n in enumerate(n_arr):
        n = int(n)
        lo = max(0, K - (N - n))
        hi = min(K, n)
        pmf = np.zeros(K + 1)
        pmf[lo] = stats.hypergeom.pmf(lo, N, n, K)
        for k in range(lo, hi):
            pmf[k + 1] = pmf[k] * (n - k) * (K - k) / ((k + 1) * (N - n - K + k + 1))
        sf = np.cumsum(pmf[::-1])[::-1]
        sf = np.clip(sf, 0, 1)
        for k in range(1, K + 1):
            tab[i, k] = sf[k] if k <= hi else 0.0
        tab[i, 0] = 1.0
    return tab

def ora_counts_perm(K, n_perm):
    """Permute query membership: draw K random genes from the 22,746 background."""
    counts = {lib: [] for lib in LIBRARIES}
    mins = {lib: [] for lib in LIBRARIES}
    lut = {lib: hyper_sf_table(K, set_sizes[lib]) for lib in LIBRARIES}
    for _ in range(n_perm):
        pick = rng.choice(N, size=K, replace=False)
        qm = np.zeros(N, np.float32)
        qm[pick] = 1.0
        for lib in LIBRARIES:
            n = set_sizes[lib]
            k = (M[lib] @ qm).astype(int)
            valid = (n >= MIN_SET) & (n <= MAX_SET)
            p = lut[lib][np.arange(len(n)), np.minimum(k, K)]
            q = bh(p[valid])
            counts[lib].append(int(np.sum(q <= FDR)))
            mins[lib].append(float(q.min()))
    return counts, mins

def fast_rank_q(stat):
    """Same MWU + BH as rank_scores, returning {lib: (q, z, valid)} without DataFrame overhead."""
    r = stats.rankdata(stat, method="average")
    _, cnt = np.unique(stat, return_counts=True)
    tie_term = np.sum(cnt.astype(float) ** 3 - cnt)
    out = {}
    for lib in LIBRARIES:
        n1 = set_sizes[lib]
        n2 = N - n1
        R1 = (M[lib] @ r.astype(np.float32)).astype(float)
        U = R1 - n1 * (n1 + 1) / 2.0
        mu = n1 * n2 / 2.0
        var = (n1 * n2 / 12.0) * ((N + 1) - tie_term / (N * (N - 1.0)))
        z = (U - mu) / np.sqrt(var)
        p = 2 * stats.norm.sf(np.abs(z))
        valid = (n1 >= MIN_SET) & (n1 <= MAX_SET)
        q = np.full(len(n1), np.nan)
        q[valid] = bh(p[valid])
        out[lib] = (q, z, valid)
    return out

def gsea_counts_perm(stat, n_perm):
    counts = {lib: [] for lib in LIBRARIES}
    mins = {lib: [] for lib in LIBRARIES}
    for _ in range(n_perm):
        perm = rng.permutation(stat)
        rr = fast_rank_q(perm)
        for lib in LIBRARIES:
            q, z, valid = rr[lib]
            counts[lib].append(int(np.sum(q[valid] <= FDR)))
            mins[lib].append(float(np.nanmin(q)))
    return counts, mins

t0 = time.time()
neg = {"seed": SEED, "n_permutations": N_PERM, "fdr_threshold": FDR,
       "ORA_null": "random gene lists of identical size drawn uniformly from the 22,746 tested genes",
       "rank_null": "permutation of meta_z labels across the 22,746 genes (competitive gene-label null)",
       "ORA": {}, "rank_MWU": {}}
for label, K in [("panel698_up", panel_n_up), ("panel698_down", panel_n_down)]:
    c, m = ora_counts_perm(K, N_PERM)
    for lib in LIBRARIES:
        obs = int(((ora_df["query"] == label) & (ora_df.library == lib) & ora_df.tested & (ora_df.q_BH_within_library <= FDR)).sum())
        arr = np.array(c[lib])
        neg["ORA"][f"{label}|{lib}"] = {"query_size": K, "observed_sets_q_le_0.05": obs,
            "null_mean_sets_q_le_0.05": float(arr.mean()), "null_median": float(np.median(arr)),
            "null_p95": float(np.percentile(arr, 95)), "null_max": int(arr.max()),
            "null_frac_perms_with_any_hit": float(np.mean(arr > 0)),
            "empirical_p_observed_count": float((1 + np.sum(arr >= obs)) / (N_PERM + 1))}
c, m = gsea_counts_perm(meta_z, N_PERM)
for lib in LIBRARIES:
    sub = gsea[(gsea.library == lib) & gsea.tested]
    obs = int((sub.q_BH_within_library <= FDR).sum())
    arr = np.array(c[lib])
    neg["rank_MWU"][lib] = {"observed_sets_q_le_0.05": obs,
        "observed_up": int(((sub.q_BH_within_library <= FDR) & (sub.rank_z_MWU > 0)).sum()),
        "observed_down": int(((sub.q_BH_within_library <= FDR) & (sub.rank_z_MWU < 0)).sum()),
        "null_mean_sets_q_le_0.05": float(arr.mean()), "null_median": float(np.median(arr)),
        "null_p95": float(np.percentile(arr, 95)), "null_max": int(arr.max()),
        "null_frac_perms_with_any_hit": float(np.mean(arr > 0)),
        "empirical_p_observed_count": float((1 + np.sum(arr >= obs)) / (N_PERM + 1)),
        "null_counts": arr.tolist()}
# store ORA null counts too for plotting
neg["runtime_sec"] = time.time() - t0
json.dump(neg, open(RES / "negative_control_summary.json", "w"), indent=2)

# ---------------------------------------------------------------- LOCO (re-pool DL excluding each cohort)
def dl_vec(Y, V, mask):
    """Vectorized DerSimonian-Laird across genes. Y,V: genes x cohorts; mask: cohorts included."""
    Ym = np.where(mask[None, :], Y, np.nan)
    Vm = np.where(mask[None, :], V, np.nan)
    present = np.isfinite(Ym) & np.isfinite(Vm)
    k = present.sum(1)
    W = np.where(present, 1.0 / Vm, 0.0)
    Yf = np.where(present, Ym, 0.0)
    sw = W.sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        th_fe = (W * Yf).sum(1) / sw
        Q = (W * (Yf - th_fe[:, None]) ** 2 * present).sum(1)
        C = sw - (W ** 2).sum(1) / sw
        dfree = k - 1
        tau2 = np.where(C > 0, np.maximum(0.0, (Q - dfree) / C), 0.0)
        Wr = np.where(present, 1.0 / (Vm + tau2[:, None]), 0.0)
        swr = Wr.sum(1)
        th = (Wr * Yf).sum(1) / swr
        se = np.sqrt(1.0 / swr)
        z = th / se
    z = np.where(k >= 2, z, np.nan)
    return z, k

summary = json.load(open(summary_json))
manifest = summary["cohort_manifest"]
ALIAS_OK = True
cohort_rows = []
zmaps, vmaps = {}, {}
cohort_hash_ok = {}
for c in manifest:
    p = COHORT_DIR / c["file"]
    h = sha256(p)
    cohort_hash_ok[c["cohort"]] = (h == c["csv_sha256"])
    d = pd.read_csv(p)
    d = d.rename(columns={d.columns[0]: "gene"})
    d["gene"] = d["gene"].astype(str).str.strip().str.upper()
    if "CTGF" in set(d.gene) and "CCN2" not in set(d.gene):
        d.loc[d.gene == "CTGF", "gene"] = "CCN2"
    d = d.dropna(subset=["gene", "t_stat", "age_slope_per_decade", "p_value", "q_value_BH"])
    d = d[np.isfinite(d.t_stat) & np.isfinite(d.age_slope_per_decade)]
    d = d.sort_values("p_value").drop_duplicates("gene", keep="first")
    dfr = c["n"] - 2 - c["k_cov"]
    t = d.t_stat.to_numpy(float)
    r = np.clip(t / np.sqrt(t ** 2 + dfr), -0.999999, 0.999999)
    zmaps[c["cohort"]] = dict(zip(d.gene, np.arctanh(r)))
    vmaps[c["cohort"]] = 1.0 / (dfr - 1.0)
assert all(cohort_hash_ok.values()), "cohort file hash mismatch"
cohorts = [c["cohort"] for c in manifest]
Y = np.full((N, len(cohorts)), np.nan)
V = np.full((N, len(cohorts)), np.nan)
for j, cn in enumerate(cohorts):
    zm = zmaps[cn]
    Y[:, j] = [zm.get(g, np.nan) for g in genes]
    V[:, j] = np.where(np.isfinite(Y[:, j]), vmaps[cn], np.nan)
z_full_re, k_full = dl_vec(Y, V, np.ones(len(cohorts), bool))
recon_max_abs = float(np.nanmax(np.abs(z_full_re - meta_z)))
recon_corr = float(np.corrcoef(z_full_re, meta_z)[0, 1])

base = gsea.set_index(["library", "term"])
loco_rows = []
loco_sig_sets = {}
for j, cn in enumerate(cohorts):
    mask = np.ones(len(cohorts), bool)
    mask[j] = False
    zj, kj = dl_vec(Y, V, mask)
    ok = np.isfinite(zj) & (kj >= 10)
    rho_gene = float(stats.spearmanr(zj[ok], meta_z[ok]).statistic)
    rr = rank_scores(zj, universe_mask=ok).set_index(["library", "term"])
    for lib in LIBRARIES:
        b = base.loc[lib]
        l = rr.loc[lib]
        common = b.index[b.tested & l.tested.reindex(b.index).fillna(False)]
        bz = b.loc[common, "rank_z_MWU"]
        lz = l.loc[common, "rank_z_MWU"]
        rho_set = float(stats.spearmanr(bz, lz).statistic)
        bsig = common[(b.loc[common, "q_BH_within_library"] <= FDR)]
        retained = int(np.sum((l.loc[bsig, "q_BH_within_library"] <= FDR) & (np.sign(l.loc[bsig, "rank_z_MWU"]) == np.sign(b.loc[bsig, "rank_z_MWU"])))) if len(bsig) else 0
        loco_sig_sets[(cn, lib)] = set(l.index[(l.tested) & (l.q_BH_within_library <= FDR) & (np.sign(l.rank_z_MWU) == np.sign(b.reindex(l.index).rank_z_MWU))])
        loco_rows.append({"left_out_cohort": cn, "source": manifest[j]["source"], "library": lib,
                          "genes_ranked": int(ok.sum()), "spearman_gene_meta_z_vs_full": rho_gene,
                          "spearman_set_rank_z_vs_full": rho_set,
                          "full_sig_sets": int(len(bsig)), "full_sig_sets_retained_same_direction": retained,
                          "loco_sig_sets": int(((l.tested) & (l.q_BH_within_library <= FDR)).sum())})
loco = pd.DataFrame(loco_rows)
loco.to_csv(RES / "loco_stability.csv", index=False)

# per-set LOCO retention frequency
ret_rows = []
loco_rank_cache = {}
for lib in LIBRARIES:
    b = base.loc[lib]
    bsig = b.index[b.tested & (b.q_BH_within_library <= FDR)]
    for nm in bsig:
        n_ret = sum(nm in loco_sig_sets[(cn, lib)] for cn in cohorts)
        ret_rows.append({"library": lib, "term": nm, "full_rank_z": float(b.loc[nm, "rank_z_MWU"]),
                         "full_q": float(b.loc[nm, "q_BH_within_library"]),
                         "loco_runs_significant_same_direction": n_ret, "loco_runs": len(cohorts)})
pd.DataFrame(ret_rows).to_csv(RES / "loco_set_retention.csv", index=False)

# ---------------------------------------------------------------- cross-platform replication
xp_rows = []
gi = {lib: g_geo[g_geo.library == lib].set_index("term") for lib in LIBRARIES}
ti = {lib: g_gtex[g_gtex.library == lib].set_index("term") for lib in LIBRARIES}
for lib in LIBRARIES:
    b = base.loc[lib]
    for nm in b.index[b.tested]:
        row = {"library": lib, "term": nm,
               "full_rank_z": b.loc[nm, "rank_z_MWU"], "full_q": b.loc[nm, "q_BH_within_library"],
               "geo_rank_z": gi[lib].loc[nm, "rank_z_MWU"], "geo_p": gi[lib].loc[nm, "p_MWU_two_sided"], "geo_q": gi[lib].loc[nm, "q_BH_within_library"],
               "gtex_rank_z": ti[lib].loc[nm, "rank_z_MWU"], "gtex_p": ti[lib].loc[nm, "p_MWU_two_sided"], "gtex_q": ti[lib].loc[nm, "q_BH_within_library"]}
        s0 = np.sign(row["full_rank_z"])
        row["replicated_both_platforms_q05_same_sign"] = bool(row["full_q"] <= FDR and row["geo_q"] <= FDR and row["gtex_q"] <= FDR
                                                            and np.sign(row["geo_rank_z"]) == s0 and np.sign(row["gtex_rank_z"]) == s0)
        row["nominal_both_platforms_p05_same_sign"] = bool(row["full_q"] <= FDR and row["geo_p"] <= 0.05 and row["gtex_p"] <= 0.05
                                                         and np.sign(row["geo_rank_z"]) == s0 and np.sign(row["gtex_rank_z"]) == s0)
        xp_rows.append(row)
xp = pd.DataFrame(xp_rows)
xp.to_csv(RES / "cross_platform_rank_replication.csv", index=False)
platform_set_rho = {}
for lib in LIBRARIES:
    a = gi[lib]; b = ti[lib]
    common = a.index[a.tested & b.tested.reindex(a.index).fillna(False)]
    platform_set_rho[lib] = float(stats.spearmanr(a.loc[common, "rank_z_MWU"], b.loc[common, "rank_z_MWU"]).statistic)
both_gene = np.isfinite(geo_z) & np.isfinite(gtex_z)
gene_platform_rho = float(stats.spearmanr(geo_z[both_gene], gtex_z[both_gene]).statistic)

# ---------------------------------------------------------------- summaries
def top(d, lib, sign, n=10, qcol="q_BH_within_library", zcol=None):
    x = d[(d.library == lib) & d.tested]
    if zcol:
        x = x[np.sign(x[zcol]) == sign]
    x = x.sort_values([qcol, "p_fisher_greater"] if qcol in x and "p_fisher_greater" in x else [qcol])
    cols = [c for c in ["term", "overlap_k", "set_size_in_background", "fold_enrichment", "p_fisher_greater", "rank_z_MWU", "AUC", qcol] if c in x]
    return x[cols].head(n).to_dict("records")

results = {
    "input_sha256": input_hashes,
    "libraries": lib_info,
    "geneset_provenance": prov,
    "background_genes": N,
    "panel": {"n": int(in_panel.sum()), "up": panel_n_up, "down": panel_n_down},
    "mwu_vs_scipy_max_rel_diff_hallmark": mwu_check_rel,
    "loco_reconstruction": {"max_abs_diff_meta_z": recon_max_abs, "pearson_corr": recon_corr,
                            "cohort_hashes_all_match": all(cohort_hash_ok.values()), "n_cohorts": len(cohorts)},
    "ORA_significant_counts": {},
    "ORA_top": {},
    "rank_significant_counts": {},
    "rank_top": {},
    "heterogeneity": {},
    "cross_platform": {"gene_spearman_geo_vs_gtex_meta_z": gene_platform_rho, "set_spearman_geo_vs_gtex_rank_z": platform_set_rho},
}
for label in ["panel698_up", "panel698_down", "panel698_all"]:
    for lib in LIBRARIES:
        x = ora_df[(ora_df["query"] == label) & (ora_df.library == lib) & ora_df.tested]
        results["ORA_significant_counts"][f"{label}|{lib}"] = {"tested": int(len(x)), "q_le_0.05": int((x.q_BH_within_library <= 0.05).sum()),
                                                              "q_le_0.10": int((x.q_BH_within_library <= 0.10).sum()), "q_le_0.25": int((x.q_BH_within_library <= 0.25).sum())}
        results["ORA_top"][f"{label}|{lib}"] = top(ora_df[ora_df["query"] == label], lib, 0, 10)
for lib in LIBRARIES:
    x = gsea[(gsea.library == lib) & gsea.tested]
    s = x[x.q_BH_within_library <= FDR]
    results["rank_significant_counts"][lib] = {"tested": int(len(x)), "q_le_0.05": int(len(s)),
                                               "up": int((s.rank_z_MWU > 0).sum()), "down": int((s.rank_z_MWU < 0).sum())}
    results["rank_top"][f"{lib}|up"] = top(gsea, lib, +1, 12, zcol="rank_z_MWU")
    results["rank_top"][f"{lib}|down"] = top(gsea, lib, -1, 12, zcol="rank_z_MWU")
for label, mask in strata.items():
    results["heterogeneity"][label] = {"n_genes": int(mask.sum())}
    for lib in LIBRARIES:
        x = het_ora[(het_ora.stratum == label) & (het_ora.library == lib) & het_ora.tested]
        results["heterogeneity"][label][lib] = {"q_le_0.05": int((x.q_BH_within_library <= 0.05).sum()),
                                                "q_le_0.25": int((x.q_BH_within_library <= 0.25).sum()),
                                                "top5": top(het_ora[het_ora.stratum == label], lib, 0, 5)}
for lib in LIBRARIES:
    x = i2rank[(i2rank.library == lib) & i2rank.tested]
    s = x[x.q_BH_within_library <= FDR]
    results["heterogeneity"][f"set_I2_rank_test|{lib}"] = {"q_le_0.05": int(len(s)),
        "more_homogeneous": int((s.homogeneity_z_MWU > 0).sum()), "more_heterogeneous": int((s.homogeneity_z_MWU < 0).sum()),
        "top_homogeneous": x.sort_values("homogeneity_z_MWU", ascending=False)[["term", "homogeneity_z_MWU", "q_BH_within_library"]].head(8).to_dict("records"),
        "top_heterogeneous": x.sort_values("homogeneity_z_MWU")[["term", "homogeneity_z_MWU", "q_BH_within_library"]].head(8).to_dict("records")}
results["heterogeneity"]["gene_counts"] = {
    "sig_q05": int(sig.sum()), "sig_I2_lt25": int((sig & (I2 < 25)).sum()), "sig_I2_gt75": int((sig & (I2 > 75)).sum()),
    "sig_I2_lt25_both_platforms": int((sig & (I2 < 25) & both_plat).sum()),
    "sig_I2_lt25_I2_eq0": int((sig & (I2 < 25) & (I2 == 0)).sum()),
    "median_n_cohorts_sig_I2_lt25": float(np.median(df.n_cohorts.to_numpy()[sig & (I2 < 25)])),
    "median_n_cohorts_sig_I2_gt75": float(np.median(df.n_cohorts.to_numpy()[sig & (I2 > 75)])),
    "panel_I2_lt25": int((in_panel & (I2 < 25)).sum()), "panel_I2_gt75": int((in_panel & (I2 > 75)).sum()),
    "panel_low_I2_genes": sorted(genes[in_panel & (I2 < 25)].tolist()),
}
xp_sig = xp[xp.full_q <= FDR]
results["cross_platform"]["full_sig_sets"] = int(len(xp_sig))
results["cross_platform"]["replicated_both_q05"] = int(xp_sig.replicated_both_platforms_q05_same_sign.sum())
results["cross_platform"]["nominal_both_p05"] = int(xp_sig.nominal_both_platforms_p05_same_sign.sum())
for lib in LIBRARIES:
    s = xp_sig[xp_sig.library == lib]
    results["cross_platform"][lib] = {"full_sig": int(len(s)), "replicated_both_q05": int(s.replicated_both_platforms_q05_same_sign.sum()),
                                      "nominal_both_p05": int(s.nominal_both_platforms_p05_same_sign.sum())}
ret = pd.DataFrame(ret_rows)
results["loco"] = {"min_spearman_set_rank_z": float(loco.spearman_set_rank_z_vs_full.min()),
                   "median_spearman_set_rank_z": float(loco.spearman_set_rank_z_vs_full.median()),
                   "min_spearman_gene": float(loco.spearman_gene_meta_z_vs_full.min()),
                   "sets_retained_in_all_31": int((ret.loco_runs_significant_same_direction == 31).sum()) if len(ret) else 0,
                   "sets_retained_in_ge_28": int((ret.loco_runs_significant_same_direction >= 28).sum()) if len(ret) else 0,
                   "n_full_sig_sets": int(len(ret))}
json.dump(results, open(RES / "results_summary.json", "w"), indent=2, default=float)

# ---------------------------------------------------------------- figures
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 200})

def pick(d, lib, sign, n, zcol):
    x = d[(d.library == lib) & d.tested & (np.sign(d[zcol]) == sign)].copy()
    return x

fig, axes = plt.subplots(2, 2, figsize=(13, 11))
for col, lib in enumerate(["MSigDB_Hallmark_2020", "Reactome_2022"]):
    ax = axes[0, col]
    x = gsea[(gsea.library == lib) & gsea.tested].copy()
    up = x[x.rank_z_MWU > 0].sort_values("rank_z_MWU", ascending=False).head(10)
    dn = x[x.rank_z_MWU < 0].sort_values("rank_z_MWU").head(10)
    xx = pd.concat([dn.sort_values("rank_z_MWU", ascending=False), up.sort_values("rank_z_MWU", ascending=False)])
    xx = xx.iloc[::-1]
    colors = ["#c0392b" if (q <= FDR and z > 0) else "#2471a3" if (q <= FDR) else "#b0b0b0" for z, q in zip(xx.rank_z_MWU, xx.q_BH_within_library)]
    labels = [t if len(t) <= 60 else t[:57] + "..." for t in xx.term]
    ax.barh(range(len(xx)), xx.rank_z_MWU, color=colors)
    ax.set_yticks(range(len(xx)))
    ax.set_yticklabels(labels, fontsize=7.5)
    ax.axvline(0, color="k", lw=0.6)
    ax.set_xlabel("Mann-Whitney rank z (signed meta_z ranking, 22,746 genes)")
    ax.set_title(f"{'A' if col == 0 else 'B'}. Rank-based enrichment: {lib}\n(top 10 up / top 10 down; grey = BH q > 0.05)", fontsize=9.5)
for col, label in enumerate(["panel698_up", "panel698_down"]):
    ax = axes[1, col]
    x = ora_df[(ora_df["query"] == label) & ora_df.tested & ora_df.library.isin(["MSigDB_Hallmark_2020", "Reactome_2022"])].copy()
    x = x.sort_values(["q_BH_within_library", "p_fisher_greater"]).head(15).iloc[::-1]
    vals = -np.log10(np.clip(x.q_BH_within_library, 1e-300, 1))
    colors = ["#c0392b" if label.endswith("up") else "#2471a3"] * len(x)
    colors = [c if q <= FDR else "#b0b0b0" for c, q in zip(colors, x.q_BH_within_library)]
    labels = [f"[{'H' if l.startswith('MSigDB') else 'R'}] " + (t if len(t) <= 55 else t[:52] + "...") for l, t in zip(x.library, x.term)]
    ax.barh(range(len(x)), vals, color=colors)
    ax.set_yticks(range(len(x)))
    ax.set_yticklabels(labels, fontsize=7.5)
    ax.axvline(-np.log10(FDR), color="k", ls="--", lw=0.7)
    K = panel_n_up if label.endswith("up") else panel_n_down
    ax.set_xlabel("-log10 BH q (within library)")
    ax.set_title(f"{'C' if col == 0 else 'D'}. ORA of {K} concordant genes {'UP' if label.endswith('up') else 'DOWN'} with age\n(Hallmark [H] + Reactome [R]; background = 22,746 tested genes)", fontsize=9.5)
fig.suptitle("Pan-Tissue Aging Atlas v10.0 - Round 1 pathway enrichment (real Enrichr GMT libraries)", fontsize=12)
fig.tight_layout(rect=(0, 0, 1, 0.97), w_pad=3.0)
fig.savefig(FIG / "fig1_pan_tissue_hallmark_reactome.png", dpi=200)
plt.close(fig)

fig, axes = plt.subplots(2, 2, figsize=(13, 10))
ax = axes[0, 0]
bins = np.linspace(0, 100, 41)
ax.hist(I2, bins=bins, color="#d5d8dc", label=f"all tested genes (n={N:,})")
ax.hist(I2[sig], bins=bins, color="#5d6d7e", alpha=0.8, label=f"q_BH<=0.05 (n={int(sig.sum()):,})")
ax.hist(I2[in_panel], bins=bins, color="#e67e22", alpha=0.8, label="698 concordant panel")
ax.axvline(25, color="g", ls="--", lw=0.8)
ax.axvline(75, color="r", ls="--", lw=0.8)
ax.set_xlabel("DerSimonian-Laird I² (%)")
ax.set_ylabel("genes")
ax.legend(fontsize=7.5)
ax.set_title("A. Heterogeneity distribution", fontsize=10)

ax = axes[0, 1]
lib = "MSigDB_Hallmark_2020"
rows = []
for label, short in [("sig_lowI2_lt25_all", "sig & I²<25%"), ("sig_lowI2_lt25_bothplat_all", "sig & I²<25%, both platforms"),
                     ("sig_highI2_gt75_up", "sig & I²>75% up"), ("sig_highI2_gt75_down", "sig & I²>75% down"),
                     ("panel698_up", "panel up"), ("panel698_down", "panel down")]:
    if label.startswith("panel"):
        x = ora_df[(ora_df["query"] == label) & (ora_df.library == lib)].set_index("term")
    else:
        x = het_ora[(het_ora.stratum == label) & (het_ora.library == lib)].set_index("term")
    rows.append(pd.Series(-np.log10(np.clip(x.q_BH_within_library, 1e-300, 1)), name=short))
hm = pd.concat(rows, axis=1)
order = hm.max(axis=1).sort_values(ascending=False).head(20).index
hm = hm.loc[order]
im = ax.imshow(hm.values, aspect="auto", cmap="viridis", vmin=0)
ax.set_xticks(range(hm.shape[1]))
ax.set_xticklabels([c.replace("sig & ", "sig, ").replace("both platforms", "both plat.") for c in hm.columns], rotation=35, ha="right", fontsize=7)
ax.set_yticks(range(hm.shape[0]))
ax.set_yticklabels(hm.index, fontsize=7)
for i in range(hm.shape[0]):
    for j in range(hm.shape[1]):
        v = hm.values[i, j]
        if v >= -np.log10(FDR):
            ax.text(j, i, "*", ha="center", va="center", color="white", fontsize=8)
fig.colorbar(im, ax=ax, fraction=0.04, label="-log10 ORA q")
ax.set_title("B. Hallmark ORA across heterogeneity strata (* q<=0.05)", fontsize=10)

ax = axes[1, 0]
width = 0.25
for i, lib in enumerate(LIBRARIES):
    arr = np.array(neg["rank_MWU"][lib]["null_counts"])
    ax.hist(arr, bins=np.arange(0, max(arr.max(), 1) + 3) - 0.5, alpha=0.6, label=f"{lib} null (mean {arr.mean():.2f})")
ax.set_xlabel("gene sets with BH q<=0.05 per permutation")
ax.set_ylabel("permutations (of 1,000)")
txt = "\n".join([f"{lib}: observed {neg['rank_MWU'][lib]['observed_sets_q_le_0.05']}" for lib in LIBRARIES])
ax.text(0.98, 0.95, "Observed:\n" + txt, transform=ax.transAxes, ha="right", va="top", fontsize=7.5)
ax.legend(fontsize=7, loc="center right")
ax.set_title("C. Negative control: permuted meta_z labels, rank MWU", fontsize=10)

ax = axes[1, 1]
for lib, mk in zip(LIBRARIES, ["o", "s", "^"]):
    sub = loco[loco.library == lib]
    ax.plot(range(len(sub)), sub.spearman_set_rank_z_vs_full, marker=mk, ms=3.5, lw=0.8, label=lib)
ax.set_xticks(range(len(cohorts)))
ax.set_xticklabels(cohorts, rotation=90, fontsize=6)
ax.set_ylabel("Spearman rho of set rank-z (LOCO vs full)")
ax.set_ylim(min(0.5, loco.spearman_set_rank_z_vs_full.min() - 0.05), 1.005)
ax.legend(fontsize=7, loc="lower left")
ax.set_title("D. Leave-one-cohort-out stability of pathway rank enrichment", fontsize=10)
fig.tight_layout(w_pad=2.5)
fig.savefig(FIG / "fig2_heterogeneity_and_controls.png", dpi=200)
plt.close(fig)

import shutil
for _f in ["fig1_pan_tissue_hallmark_reactome.png", "fig2_heterogeneity_and_controls.png"]:
    shutil.copy(FIG / _f, ROOT / _f)
print(json.dumps({k: results[k] for k in ["mwu_vs_scipy_max_rel_diff_hallmark", "loco_reconstruction", "ORA_significant_counts", "rank_significant_counts", "cross_platform", "loco"]}, indent=1, default=float))
print("neg ORA", json.dumps({k: {kk: vv for kk, vv in v.items()} for k, v in neg["ORA"].items()}, indent=1))
print("neg rank", json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "null_counts"} for k, v in neg["rank_MWU"].items()}, indent=1))
