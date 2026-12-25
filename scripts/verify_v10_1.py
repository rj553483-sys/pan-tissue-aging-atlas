#!/usr/bin/env python3
"""Automated verification suite for Pan-Tissue Aging Atlas v10.1."""
import hashlib
import json
import subprocess
import sys
from pathlib import Path
import pandas as pd
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent
PW = ROOT / "results" / "pathway"
FIG = ROOT / "figures"

def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _cells(line: str):
    line = line.strip()
    if line.startswith("|"):
        line = line[1:]
    if line.endswith("|"):
        line = line[:-1]
    return [c.strip() for c in line.split("|")]


def parse_md_table(md_text: str, caption_prefix: str):
    lines = md_text.splitlines()
    idx = next(i for i, l in enumerate(lines) if l.strip().startswith(caption_prefix))
    j = idx + 1
    while j < len(lines) and not lines[j].strip().startswith("|"):
        j += 1
    header = _cells(lines[j])
    j += 2  # skip separator
    rows = []
    while j < len(lines) and lines[j].strip().startswith("|"):
        rows.append(dict(zip(header, _cells(lines[j]))))
        j += 1
    return rows


def _norm_term(t: str) -> str:
    import re
    t = t.replace("\\", "")
    t = re.sub(r"\s*\((R-HSA-\d+)\)", r" \1", t)
    return re.sub(r"\s+", " ", t).strip()


def _num(s: str) -> float:
    return float(s.replace("−", "-").replace("+", "").replace(",", ""))


def _sci_matches(printed: str, value: float) -> bool:
    """Printed scientific notation (e.g. 4.667e-24) must equal the CSV value rounded to the printed precision."""
    printed = printed.replace("−", "-")
    mant = printed.lower().split("e")[0]
    dec = len(mant.split(".")[1]) if "." in mant else 0
    return f"{value:.{dec}e}" == printed.lower()


def _fixed_matches(printed: str, value: float) -> bool:
    printed_clean = printed.replace("−", "-").replace("+", "")
    dec = len(printed_clean.split(".")[1]) if "." in printed_clean else 0
    return f"{abs(value):.{dec}f}" == printed_clean.lstrip("-") and ((value < 0) == printed_clean.startswith("-"))


def verify_tables(ora, gm):
    md_text = (ROOT / "Pan-Tissue_Aging_Atlas_v10.1.md").read_text(encoding="utf-8")
    lib_of = {"Hallmark": "MSigDB_Hallmark_2020", "Reactome": "Reactome_2022", "GO BP": "GO_Biological_Process_2023"}

    # ---- Table 3.1: descriptive ORA, every row checked against p-sorted ora_results.csv
    rows = parse_md_table(md_text, "**Table 3.1.")
    assert rows, "Table 3.1 not found"
    groups = {}
    for r in rows:
        groups.setdefault((r["Direction"], r["Library"]), []).append(r)
    expected_groups = [(d, l) for d in ("Up (K=206)", "Down (K=492)") for l in ("Hallmark", "Reactome", "GO BP")]
    assert list(groups) == expected_groups, f"Table 3.1 group order unexpected: {list(groups)}"
    checked = 0
    for (d, l), grp in groups.items():
        query = "panel698_up" if d.startswith("Up") else "panel698_down"
        s = ora[(ora["query"] == query) & (ora.library == lib_of[l]) & ora.tested & (ora.q_BH_within_library <= 0.05)]
        s = s.sort_values(["p_fisher_greater", "term"], kind="mergesort").reset_index(drop=True)
        ranks = [int(r["Rank"]) for r in grp]
        assert ranks == list(range(1, len(grp) + 1)), f"Table 3.1 {d} {l}: ranks not consecutive from 1: {ranks}"
        for r in grp:
            k = int(r["Rank"]) - 1
            e = s.iloc[k]
            assert _norm_term(r["Term"]) == _norm_term(e.term), f"Table 3.1 {d} {l} rank {k+1}: term {r['Term']!r} != p-sorted CSV {e.term!r}"
            ok, ss = r["Overlap k / Set"].split("/")
            assert int(ok) == int(e.overlap_k) and int(ss) == int(e.set_size_in_background), f"Table 3.1 {d} {l} rank {k+1}: overlap mismatch"
            assert _fixed_matches(r["Fold"], e.fold_enrichment), f"Table 3.1 {d} {l} rank {k+1}: fold {r['Fold']} != {e.fold_enrichment}"
            assert _sci_matches(r["p"], e.p_fisher_greater), f"Table 3.1 {d} {l} rank {k+1}: p {r['p']} != {e.p_fisher_greater}"
            assert _sci_matches(r["BH q"], e.q_BH_within_library), f"Table 3.1 {d} {l} rank {k+1}: q {r['BH q']} != {e.q_BH_within_library}"
            checked += 1
    n31 = checked

    # ---- Table 3.2: competitive MWU, every row checked against p-sorted gsea_rank_results.csv
    rows = parse_md_table(md_text, "**Table 3.2.")
    assert rows, "Table 3.2 not found"
    groups = {}
    for r in rows:
        groups.setdefault((r["Direction"], r["Library"]), []).append(r)
    expected_groups = [(d, l) for d in ("Up (z > 0)", "Down (z < 0)") for l in ("Hallmark", "Reactome", "GO BP")]
    assert list(groups) == expected_groups, f"Table 3.2 group order unexpected: {list(groups)}"
    checked = 0
    for (d, l), grp in groups.items():
        direction = "up_with_age" if d.startswith("Up") else "down_with_age"
        s = gm[(gm.direction == direction) & (gm.library == lib_of[l]) & (gm.q_BH_within_library <= 0.05)]
        s = s.sort_values(["p_MWU_two_sided", "term"], kind="mergesort").reset_index(drop=True)
        ranks = [int(r["Rank"]) for r in grp]
        assert ranks == list(range(1, len(grp) + 1)), f"Table 3.2 {d} {l}: ranks not consecutive from 1: {ranks}"
        for r in grp:
            k = int(r["Rank"]) - 1
            e = s.iloc[k]
            assert _norm_term(r["Term"]) == _norm_term(e.term), f"Table 3.2 {d} {l} rank {k+1}: term {r['Term']!r} != p-sorted CSV {e.term!r}"
            assert int(r["n"]) == int(e.n_set_in_universe), f"Table 3.2 {d} {l} rank {k+1}: n mismatch"
            assert _fixed_matches(r["Rank z"], e.rank_z_MWU), f"Table 3.2 {d} {l} rank {k+1}: z {r['Rank z']} != {e.rank_z_MWU}"
            assert abs(_num(r["AUC"]) - e.AUC) <= 0.0005 + 1e-12, f"Table 3.2 {d} {l} rank {k+1}: AUC mismatch"
            assert _sci_matches(r["p"], e.p_MWU_two_sided), f"Table 3.2 {d} {l} rank {k+1}: p {r['p']} != {e.p_MWU_two_sided}"
            assert _sci_matches(r["BH q"], e.q_BH_within_library), f"Table 3.2 {d} {l} rank {k+1}: q {r['BH q']} != {e.q_BH_within_library}"
            checked += 1
    print(f"[PASS] Table 3.1 ({n31} rows) and Table 3.2 ({checked} rows): every row matches the strictly p-sorted CSV order, terms, and values.")

def main():
    # 1. Locked v10.0 core artifacts unchanged
    assert sha256(ROOT / "results" / "pan_tissue_v10_meta_analysis.csv") == "e4dc141bbda1f2c60b7d2f89e48ce167c7ad56684b46243e3be2e6c1a19cbad7"
    assert sha256(ROOT / "bio" / "validated_pc1.txt") == "00a26b1960ce011b13cbe81f4b4f888dc9181dad17679923d5b3ff7f531443e0"
    print("[PASS] Locked v10.0 meta-analysis CSV and 698-gene panel SHA-256 unchanged.")

    # 2. Checksums manifest 100% green
    r = subprocess.run(["sha256sum", "-c", "checksums.sha256"], cwd=ROOT, capture_output=True, text=True)
    assert r.returncode == 0, f"checksums failed:\n{r.stdout}\n{r.stderr}"
    print(f"[PASS] checksums.sha256 verified ({len(r.stdout.strip().splitlines())} files OK).")

    # 3. Figures 4-6 exist and are 300 DPI
    for name in ["fig4_pathway_enrichment_dotplot.png", "fig5_heterogeneity_I2_stratification.png", "fig6_permutation_loco_concordance.png"]:
        p = FIG / name
        assert p.exists(), f"Missing {p}"
        im = Image.open(p)
        dpi = im.info.get("dpi", (0, 0))[0]
        assert dpi >= 299.0, f"{name} DPI too low: {dpi}"
    print("[PASS] Figures 4–6 present at 300 DPI.")

    # 4. Headline CSV numbers & strict p-sorting checks
    ora = pd.read_csv(PW / "ora_results.csv")
    g = pd.read_csv(PW / "gsea_rank_results.csv")
    gm = g[(g.ranking == "meta_z_DL_31cohort") & g.tested]
    h_up = ora[(ora["query"] == "panel698_up") & (ora.library == "MSigDB_Hallmark_2020") & ora.tested & (ora.q_BH_within_library <= 0.05)].sort_values(["p_fisher_greater", "term"])
    assert len(h_up) == 18
    assert h_up.iloc[0].term == "Interferon Gamma Response"
    assert h_up.iloc[2].term == "Allograft Rejection"
    assert h_up.iloc[6].term == "Inflammatory Response"
    go_up = ora[(ora["query"] == "panel698_up") & (ora.library == "GO_Biological_Process_2023") & ora.tested & (ora.q_BH_within_library <= 0.05)].sort_values(["p_fisher_greater", "term"])
    assert go_up.iloc[0].term == "Response To Cytokine (GO:0034097)"
    assert int((gm.q_BH_within_library <= 0.05).sum()) == 1517

    power = json.loads((PW / "audit_lowI2_power.json").read_text())
    assert power["lowI2_platform"]["n"] == 188
    assert abs(power["lowI2_platform"]["median_n_cohorts"] - 13.0) < 1e-9
    assert abs(power["coverage_matched_188"]["frac_zero_all_libraries"] - 0.995) < 1e-9
    assert abs(power["annotation_and_coverage_matched_188"]["frac_zero_all_libraries"] - 1.0) < 1e-9
    assert power["sig_k_ge_25_I2_lt_50"]["Hallmark"]["sig"] == 6
    print("[PASS] Pathway CSVs and low-I² power JSON verified.")
    verify_tables(ora, gm)

    # 5. Guardrail scan across markdown, README, CITATION, and build scripts
    forbidden = ["CVTC", "Chippewa Valley", "Dr. Jacob", "PhD", "GEO (microarray, 17 cohorts)", "GEO microarray, 17 cohorts"]
    for rel in ["Pan-Tissue_Aging_Atlas_v10.1.md", "README.md", "REPRODUCIBILITY_KIT_README.md", "CITATION.cff", "scripts/build_pdf.py", "scripts/generate_pathway_figures.py"]:
        txt = (ROOT / rel).read_text(encoding="utf-8")
        for bad in forbidden:
            assert bad not in txt, f"Forbidden string {bad!r} found in {rel}"
    print("[PASS] Zero forbidden affiliation/label strings across all manuscript & metadata files.")

    # 6. PDF exists, non-empty, valid via pdfinfo
    pdf = ROOT / "Pan-Tissue_Aging_Atlas_v10.1.pdf"
    assert pdf.exists() and pdf.stat().st_size > 200_000
    pi = subprocess.run(["pdfinfo", str(pdf)], capture_output=True, text=True)
    assert pi.returncode == 0
    pages = [l for l in pi.stdout.splitlines() if l.startswith("Pages:")][0]
    print(f"[PASS] PDF valid ({pdf.stat().st_size:,} bytes, {pages}).")
    print("ALL v10.1 VERIFICATION CHECKS PASSED.")

if __name__ == "__main__":
    main()
