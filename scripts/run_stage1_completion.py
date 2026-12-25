#!/usr/bin/env python3
"""
Stage 1 completion: independent re-verification of ORA / rank enrichment, 1,000 gene-label
permutation negative controls (per-permutation table), LOCO + cross-platform stability.
READ-ONLY on /workspace/polish-sweep/pan-tissue-aging-atlas and /workspace/peer-benchmark.
Writes only under /workspace/sim-audit/pan-tissue/.
"""
import hashlib, json, time, sys
def log(*a):
    print(f"[{time.time()-T0:7.1f}s]", *a, flush=True)
T0 = time.time()
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

SEED = 20261224
N_PERM = 1000
ROOT = Path("/workspace/sim-audit/pan-tissue")
GS = ROOT / "genesets"; RES = ROOT / "results"
LOCKED = Path("/workspace/polish-sweep/pan-tissue-aging-atlas")
COHORT_DIR = Path("/workspace/peer-benchmark/12-aging-work/results")
LIBS = ["MSigDB_Hallmark_2020", "Reactome_2022", "GO_Biological_Process_2023"]
MIN_SET, MAX_SET, FDR = 10, 500, 0.05

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 16), b""): h.update(c)
    return h.hexdigest()

def bh(p):
    p = np.asarray(p, float); n = p.size
    o = np.argsort(p, kind="mergesort"); r = p[o]
    q = r * n / np.arange(1, n + 1); q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q); out[o] = np.clip(q, 0, 1); return out

meta_csv = LOCKED / "results/pan_tissue_v10_meta_analysis.csv"
panel_txt = LOCKED / "bio/validated_pc1.txt"
assert sha256(meta_csv) == "e4dc141bbda1f2c60b7d2f89e48ce167c7ad56684b46243e3be2e6c1a19cbad7"
assert sha256(panel_txt) == "00a26b1960ce011b13cbe81f4b4f888dc9181dad17679923d5b3ff7f531443e0"
df = pd.read_csv(meta_csv); df["gene"] = df.gene.astype(str).str.strip().str.upper()
assert len(df) == df.gene.nunique() == 22746
panel = pd.read_csv(panel_txt, sep="\t", comment="#"); panel["gene"] = panel.gene.str.strip().str.upper()
genes = df.gene.to_numpy(); gidx = {g: i for i, g in enumerate(genes)}; N = len(genes)
meta_z = df.meta_z.to_numpy(float); I2 = df.I2_pct.to_numpy(float); qbh = df.q_BH.to_numpy(float)

prov = json.load(open(GS / "provenance.json"))
M, names, sizes, lib_info = {}, {}, {}, {}
for lib in LIBS:
    p = GS / f"{lib}.gmt"; h = sha256(p); assert h == prov[lib]["sha256"]
    gs = {}
    for line in open(p):
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3: continue
        gs.setdefault(parts[0].strip(), set()).update(x.strip().upper() for x in parts[2:] if x.strip())
    kept = [nm for nm, g in gs.items() if MIN_SET <= sum(x in gidx for x in g) <= MAX_SET]
    m = np.zeros((len(kept), N), np.float32)
    for i, nm in enumerate(kept):
        for x in gs[nm]:
            if x in gidx: m[i, gidx[x]] = 1
    M[lib] = m; names[lib] = kept; sizes[lib] = m.sum(1).astype(int)
    lib_info[lib] = {"sha256": h, "gmt_sets": len(gs), "sets_tested": len(kept)}
valid = {lib: (sizes[lib] >= MIN_SET) & (sizes[lib] <= MAX_SET) for lib in LIBS}

in_panel = np.isin(genes, panel.gene.to_numpy())
pdir = dict(zip(panel.gene, panel.direction))
pd_arr = np.array([pdir.get(g, "") for g in genes])
panel_up = in_panel & (pd_arr == "up"); panel_down = in_panel & (pd_arr == "down")

log("loaded");
# ---------------- independent ORA recompute ----------------
def ora(mask):
    K = int(mask.sum()); out = {}
    for lib in LIBS:
        n = sizes[lib]; k = (M[lib] @ mask.astype(np.float32)).astype(int)
        p = np.array([stats.hypergeom.sf(kk - 1, N, nn, K) if kk > 0 else 1.0 for kk, nn in zip(k, n)])
        q = bh(p[valid[lib]]); qq = np.ones(len(n)); qq[valid[lib]] = q
        out[lib] = pd.DataFrame({"term": names[lib], "k": k, "p": p, "q": qq})
    return out

saved_ora = pd.read_csv(RES / "ora_results.csv")
ora_check = {}
for label, mask in [("panel698_up", panel_up), ("panel698_down", panel_down), ("panel698_all", in_panel)]:
    o = ora(mask)
    for lib in LIBS:
        s = saved_ora[(saved_ora["query"] == label) & (saved_ora.library == lib)].set_index("term").loc[names[lib]]
        mine = o[lib].set_index("term")
        ora_check[f"{label}|{lib}"] = {
            "max_abs_diff_p": float(np.max(np.abs(s.p_fisher_greater.to_numpy() - mine.p.to_numpy()))),
            "max_abs_diff_q": float(np.max(np.abs(s.q_BH_within_library.to_numpy() - mine.q.to_numpy()))),
            "overlap_k_identical": bool((s.overlap_k.to_numpy() == mine.k.to_numpy()).all()),
            "n_q_le_0.05": int((mine.q <= FDR).sum())}

log("ora checked", ora_check);
# ---------------- independent rank recompute ----------------
def rank_all(stat, universe_mask=None):
    if universe_mask is None: universe_mask = np.isfinite(stat)
    um = universe_mask & np.isfinite(stat); full = bool(um.all()); iu = None if full else np.where(um)[0]
    s = stat if full else stat[iu]; Nu = s.size
    r = stats.rankdata(s, method="average")
    _, cnt = np.unique(s, return_counts=True); tie = np.sum(cnt.astype(float) ** 3 - cnt)
    out = {}
    for lib in LIBS:
        m = M[lib] if full else M[lib][:, iu]; n1 = sizes[lib] if full else m.sum(1).astype(int); n2 = Nu - n1
        R1 = (m @ r.astype(np.float32)).astype(float)
        U = R1 - n1 * (n1 + 1) / 2.0
        var = (n1 * n2 / 12.0) * ((Nu + 1) - tie / (Nu * (Nu - 1.0)))
        z = (U - n1 * n2 / 2.0) / np.sqrt(var)
        p = 2 * stats.norm.sf(np.abs(z))
        v = (n1 >= MIN_SET) & (n1 <= MAX_SET)
        q = np.full(len(n1), np.nan); q[v] = bh(p[v])
        out[lib] = (z, p, q, v, n1)
    return out

saved_g = pd.read_csv(RES / "gsea_rank_results.csv")
rank_check = {}
rankings = {"meta_z_DL_31cohort": meta_z, "theta_RE_fisher_z_effect_size": df.theta_RE_fisher_z.to_numpy(float),
            "geo_meta_z_17cohort": df.geo_meta_z.to_numpy(float), "gtex_meta_z_14tissue": df.gtex_meta_z.to_numpy(float)}
rank_res = {}
for rk, st in rankings.items():
    rr = rank_all(st); rank_res[rk] = rr
    for lib in LIBS:
        s = saved_g[(saved_g.ranking == rk) & (saved_g.library == lib)].set_index("term").loc[names[lib]]
        z, p, q, v, n1 = rr[lib]
        rank_check[f"{rk}|{lib}"] = {
            "max_abs_diff_z": float(np.nanmax(np.abs(s.rank_z_MWU.to_numpy() - z))),
            "max_abs_diff_q": float(np.nanmax(np.abs(s.q_BH_within_library.to_numpy() - q))),
            "n_q_le_0.05": int(np.nansum(q <= FDR))}

log("rank checked");
# ---------------- 1,000 permutations ----------------
t0 = time.time()
rng = np.random.default_rng(SEED)

def hyper_table(K):
    tabs = {}
    for lib in LIBS:
        n_arr = sizes[lib]; tab = np.ones((len(n_arr), K + 1))
        for i, n in enumerate(n_arr):
            n = int(n); lo = max(0, K - (N - n)); hi = min(K, n)
            pmf = np.zeros(K + 1); pmf[lo] = stats.hypergeom.pmf(lo, N, n, K)
            for k in range(lo, hi):
                pmf[k + 1] = pmf[k] * (n - k) * (K - k) / ((k + 1) * (N - n - K + k + 1))
            sf = np.clip(np.cumsum(pmf[::-1])[::-1], 0, 1)
            for k in range(1, K + 1): tab[i, k] = sf[k] if k <= hi else 0.0
        tabs[lib] = tab
    return tabs

rows = []
Kup, Kdn = int(panel_up.sum()), int(panel_down.sum())
# ORA nulls: random gene lists of the same size (same RNG stream order as original script)
for label, K, obs_mask in [("ORA_panel698_up", Kup, panel_up), ("ORA_panel698_down", Kdn, panel_down)]:
    tabs = hyper_table(K)
    log("hyper table", label)
    obs = ora(obs_mask)
    for it in range(N_PERM):
        pick = rng.choice(N, size=K, replace=False)
        qm = np.zeros(N, np.float32); qm[pick] = 1
        if it % 200 == 0: log(label, it)
        for lib in LIBS:
            k = (M[lib] @ qm).astype(int)
            p = tabs[lib][np.arange(len(k)), np.minimum(k, K)]
            q = bh(p[valid[lib]])
            rows.append({"perm": it, "null_type": label, "library": lib, "n_sets_tested": int(valid[lib].sum()),
                         "n_sets_q_le_0.05": int((q <= FDR).sum()), "min_q": float(q.min()),
                         "min_p": float(p[valid[lib]].min()), "max_abs_stat": np.nan})
# rank null: permute meta_z labels
obs_rank = rank_res["meta_z_DL_31cohort"]
null_absz = {lib: np.zeros((N_PERM, len(names[lib]))) for lib in LIBS}
for it in range(N_PERM):
    perm = rng.permutation(meta_z)
    if it % 200 == 0: log("rank perm", it)
    rr = rank_all(perm)
    for lib in LIBS:
        z, p, q, v, n1 = rr[lib]
        null_absz[lib][it] = np.abs(z)
        rows.append({"perm": it, "null_type": "rank_MWU_permuted_meta_z", "library": lib, "n_sets_tested": int(v.sum()),
                     "n_sets_q_le_0.05": int(np.nansum(q[v] <= FDR)), "min_q": float(np.nanmin(q)),
                     "min_p": float(np.nanmin(p[v])), "max_abs_stat": float(np.nanmax(np.abs(z[v])))})
perm_df = pd.DataFrame(rows)
perm_df.to_csv(RES / "permutation_negative_controls.csv", index=False)
perm_runtime = time.time() - t0

# per-set permutation p for observed rank statistics (competitive gene-label null)
setp_rows = []
for lib in LIBS:
    z, p, q, v, n1 = obs_rank[lib]
    for i, nm in enumerate(names[lib]):
        if not v[i]: continue
        ge = int(np.sum(null_absz[lib][:, i] >= abs(z[i]) - 1e-12))
        fw = int(np.sum(np.nanmax(null_absz[lib], axis=1) >= abs(z[i]) - 1e-12))
        setp_rows.append({"library": lib, "term": nm, "observed_rank_z": z[i], "observed_q_BH": q[i],
                          "perm_p_set": (1 + ge) / (N_PERM + 1),
                          "perm_p_library_max_abs_z_FWER": (1 + fw) / (N_PERM + 1)})
setp = pd.DataFrame(setp_rows)
setp.to_csv(RES / "permutation_set_level_pvalues.csv", index=False)

neg_summary = {"seed": SEED, "n_permutations": N_PERM, "runtime_sec": perm_runtime, "by_null": {}}
for (nt, lib), s in perm_df.groupby(["null_type", "library"]):
    a = s["n_sets_q_le_0.05"].to_numpy()
    if nt.startswith("ORA"):
        lab = nt.replace("ORA_", "")
        obs_n = int(((saved_ora["query"] == lab) & (saved_ora.library == lib) & saved_ora.tested & (saved_ora.q_BH_within_library <= FDR)).sum())
    else:
        zz = saved_g[(saved_g.ranking == "meta_z_DL_31cohort") & (saved_g.library == lib) & saved_g.tested]
        obs_n = int((zz.q_BH_within_library <= FDR).sum())
    ntested = int(s.n_sets_tested.iloc[0])
    neg_summary["by_null"][f"{nt}|{lib}"] = {
        "observed_sets_q_le_0.05": obs_n, "null_mean": float(a.mean()), "null_median": float(np.median(a)),
        "null_p95": float(np.percentile(a, 95)), "null_max": int(a.max()),
        "frac_perms_with_any_q_le_0.05": float(np.mean(a > 0)),
        "null_mean_fraction_of_tested_sets_called": float(a.mean() / ntested),
        "empirical_p_observed_count": float((1 + np.sum(a >= obs_n)) / (N_PERM + 1)),
        "n_sets_tested": ntested}
# compare with previously saved summary
prev = json.load(open(RES / "negative_control_summary.json"))
cmp = {}
for k, v in neg_summary["by_null"].items():
    nt, lib = k.split("|")
    pv = prev["ORA"][f"{nt.replace('ORA_', '')}|{lib}"] if nt.startswith("ORA") else prev["rank_MWU"][lib]
    cmp[k] = {"prev_null_mean": pv["null_mean_sets_q_le_0.05"], "new_null_mean": v["null_mean"],
              "prev_null_max": pv["null_max"], "new_null_max": v["null_max"],
              "prev_frac_any": pv["null_frac_perms_with_any_hit"], "new_frac_any": v["frac_perms_with_any_q_le_0.05"]}
neg_summary["comparison_with_previous_run"] = cmp

log("perms done");
# ---------------- LOCO recompute ----------------
t1 = time.time()
summary = json.load(open(LOCKED / "results/v10_meta_analysis_summary.json"))
manifest = summary["cohort_manifest"]
Y = np.full((N, len(manifest)), np.nan); V = np.full((N, len(manifest)), np.nan)
hash_ok = True
for j, c in enumerate(manifest):
    p = COHORT_DIR / c["file"]; hash_ok &= sha256(p) == c["csv_sha256"]
    d = pd.read_csv(p); d = d.rename(columns={d.columns[0]: "gene"})
    d["gene"] = d.gene.astype(str).str.strip().str.upper()
    if "CTGF" in set(d.gene) and "CCN2" not in set(d.gene): d.loc[d.gene == "CTGF", "gene"] = "CCN2"
    d = d.dropna(subset=["gene", "t_stat", "age_slope_per_decade", "p_value", "q_value_BH"])
    d = d[np.isfinite(d.t_stat) & np.isfinite(d.age_slope_per_decade)].sort_values("p_value").drop_duplicates("gene", keep="first")
    dfr = c["n"] - 2 - c["k_cov"]; t = d.t_stat.to_numpy(float)
    r = np.clip(t / np.sqrt(t ** 2 + dfr), -0.999999, 0.999999)
    zm = dict(zip(d.gene, np.arctanh(r)))
    Y[:, j] = [zm.get(g, np.nan) for g in genes]
    V[:, j] = np.where(np.isfinite(Y[:, j]), 1.0 / (dfr - 1.0), np.nan)
assert hash_ok

def dl_vec(Y, V, mask):
    Ym = np.where(mask[None, :], Y, np.nan); Vm = np.where(mask[None, :], V, np.nan)
    present = np.isfinite(Ym) & np.isfinite(Vm); k = present.sum(1)
    W = np.where(present, 1.0 / Vm, 0.0); Yf = np.where(present, Ym, 0.0); sw = W.sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        th_fe = (W * Yf).sum(1) / sw
        Q = (W * (Yf - th_fe[:, None]) ** 2 * present).sum(1)
        C = sw - (W ** 2).sum(1) / sw
        tau2 = np.where(C > 0, np.maximum(0.0, (Q - (k - 1)) / C), 0.0)
        Wr = np.where(present, 1.0 / (Vm + tau2[:, None]), 0.0); swr = Wr.sum(1)
        z = (Wr * Yf).sum(1) / swr / np.sqrt(1.0 / swr)
    return np.where(k >= 2, z, np.nan), k

cohorts = [c["cohort"] for c in manifest]
zf, kf = dl_vec(Y, V, np.ones(len(cohorts), bool))
recon = {"max_abs_diff_meta_z": float(np.nanmax(np.abs(zf - meta_z))), "cohort_hashes_all_match": bool(hash_ok)}
base = {lib: obs_rank[lib] for lib in LIBS}
loco_rows = []; retention = {(lib, nm): 0 for lib in LIBS for nm in names[lib]}
loco_z = {}
for j, cn in enumerate(cohorts):
    mask = np.ones(len(cohorts), bool); mask[j] = False
    zj, kj = dl_vec(Y, V, mask); ok = np.isfinite(zj) & (kj >= 10)
    rho_gene = float(stats.spearmanr(zj[ok], meta_z[ok]).statistic)
    rr = rank_all(zj, universe_mask=ok); log("loco", cn)
    for lib in LIBS:
        bz, bp, bq, bv, bn = base[lib]; lz, lp, lq, lv, ln = rr[lib]
        common = bv & lv
        rho_set = float(stats.spearmanr(bz[common], lz[common]).statistic)
        bsig = common & (bq <= FDR)
        ret = bsig & (lq <= FDR) & (np.sign(lz) == np.sign(bz))
        for i in np.where(ret)[0]: retention[(lib, names[lib][i])] += 1
        loco_z[(cn, lib)] = lz
        loco_rows.append({"analysis": "LOCO", "left_out": cn, "source": manifest[j]["source"], "library": lib,
                          "genes_ranked": int(ok.sum()), "spearman_gene_stat_vs_full": rho_gene,
                          "spearman_set_rank_z_vs_full": rho_set, "full_sig_sets": int(bsig.sum()),
                          "full_sig_sets_retained_same_direction": int(ret.sum()),
                          "retention_fraction": float(ret.sum() / bsig.sum()) if bsig.sum() else np.nan,
                          "sig_sets_in_this_run": int(np.nansum(lq[lv] <= FDR))})
loco_new = pd.DataFrame(loco_rows)
prev_loco = pd.read_csv(RES / "loco_stability.csv")
mm = loco_new.merge(prev_loco, left_on=["left_out", "library"], right_on=["left_out_cohort", "library"])
loco_cmp = {"rows_matched": int(len(mm)),
            "max_abs_diff_set_rho": float(np.max(np.abs(mm.spearman_set_rank_z_vs_full_x - mm.spearman_set_rank_z_vs_full_y))),
            "retained_identical": bool((mm.full_sig_sets_retained_same_direction_x == mm.full_sig_sets_retained_same_direction_y).all())}

# cross-platform rows
xp_rows = []
geo = rank_res["geo_meta_z_17cohort"]; gtex = rank_res["gtex_meta_z_14tissue"]
for src, rr in [("GEO_microarray_17cohort", geo), ("GTEx_RNAseq_14tissue", gtex)]:
    for lib in LIBS:
        bz, bp, bq, bv, bn = base[lib]; lz, lp, lq, lv, ln = rr[lib]
        common = bv & lv; bsig = common & (bq <= FDR)
        ret = bsig & (lq <= FDR) & (np.sign(lz) == np.sign(bz))
        nom = bsig & (lp <= 0.05) & (np.sign(lz) == np.sign(bz))
        same = bsig & (np.sign(lz) == np.sign(bz))
        xp_rows.append({"analysis": "cross_platform", "left_out": src, "source": src.split("_")[0], "library": lib,
                        "genes_ranked": int(np.isfinite(rankings["geo_meta_z_17cohort" if "GEO" in src else "gtex_meta_z_14tissue"]).sum()),
                        "spearman_gene_stat_vs_full": np.nan,
                        "spearman_set_rank_z_vs_full": float(stats.spearmanr(bz[common], lz[common]).statistic),
                        "full_sig_sets": int(bsig.sum()), "full_sig_sets_retained_same_direction": int(ret.sum()),
                        "retention_fraction": float(ret.sum() / bsig.sum()),
                        "sig_sets_in_this_run": int(np.nansum(lq[lv] <= FDR)),
                        "full_sig_sets_same_sign": int(same.sum()),
                        "full_sig_sets_nominal_p05_same_sign": int(nom.sum())})
# platform vs platform set rho
for lib in LIBS:
    gz, gp, gq, gv, gn = geo[lib]; tz, tp, tq, tv, tn = gtex[lib]
    common = gv & tv
    xp_rows.append({"analysis": "cross_platform_GEO_vs_GTEx", "left_out": "GEO_vs_GTEx", "source": "both", "library": lib,
                    "spearman_set_rank_z_vs_full": float(stats.spearmanr(gz[common], tz[common]).statistic)})
both = np.isfinite(df.geo_meta_z) & np.isfinite(df.gtex_meta_z)
gene_rho = float(stats.spearmanr(df.geo_meta_z[both], df.gtex_meta_z[both]).statistic)

# per-set retention columns appended as separate table section: write long format with set-level rows
prev_ret = pd.read_csv(RES / "loco_set_retention.csv")
set_rows = []
xp_saved = pd.read_csv(RES / "cross_platform_rank_replication.csv")
for lib in LIBS:
    bz, bp, bq, bv, bn = base[lib]
    for i, nm in enumerate(names[lib]):
        if not (bv[i] and bq[i] <= FDR): continue
        x = xp_saved[(xp_saved.library == lib) & (xp_saved.term == nm)].iloc[0]
        set_rows.append({"analysis": "set_level_stability", "library": lib, "term": nm, "full_rank_z": bz[i], "full_q": bq[i],
                         "loco_runs_significant_same_direction": retention[(lib, nm)], "loco_runs": len(cohorts),
                         "geo_rank_z": x.geo_rank_z, "geo_q": x.geo_q, "gtex_rank_z": x.gtex_rank_z, "gtex_q": x.gtex_q,
                         "replicated_both_platforms_q05_same_sign": bool(x.replicated_both_platforms_q05_same_sign)})
set_df = pd.DataFrame(set_rows)
pr = set_df.merge(prev_ret, on=["library", "term"])
ret_cmp = {"rows": int(len(pr)), "identical": bool((pr.loco_runs_significant_same_direction_x == pr.loco_runs_significant_same_direction_y).all())}
out = pd.concat([loco_new, pd.DataFrame(xp_rows), set_df], ignore_index=True)
out.to_csv(RES / "loco_platform_stability.csv", index=False)

checks = {"lib_info": lib_info, "ora_check": ora_check, "rank_check": rank_check, "negative_controls": neg_summary,
          "loco_reconstruction": recon, "loco_compare_previous": loco_cmp, "retention_compare_previous": ret_cmp,
          "gene_spearman_geo_vs_gtex": gene_rho, "loco_runtime_sec": time.time() - t1,
          "panel_up": Kup, "panel_down": Kdn, "panel_all": int(in_panel.sum())}
json.dump(checks, open(RES / "stage1_verification_checks.json", "w"), indent=2, default=float)
print(json.dumps(checks, indent=1, default=float))
