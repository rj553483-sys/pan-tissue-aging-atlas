#!/usr/bin/env python3
"""Deterministic Markdown-to-PDF manuscript builder for Pan-Tissue Aging Atlas v10.1."""
import base64
import html
import re
from pathlib import Path
import weasyprint

ROOT = Path(__file__).resolve().parent.parent
MD_PATH = ROOT / "Pan-Tissue_Aging_Atlas_v10.1.md"
PDF_PATH = ROOT / "Pan-Tissue_Aging_Atlas_v10.1.pdf"
FIG = ROOT / "figures"

CSS = """
@page {
  size: letter;
  margin: 0.78in 0.78in 0.84in 0.78in;
  @bottom-left {
    content: "Jacob J. Rasmussen (ORCID: 0009-0009-7084-6523)  •  Independent Researcher, Wisconsin, USA  •  December 24, 2026";
    font-family: "Liberation Sans", "DejaVu Sans", sans-serif;
    font-size: 7.0pt;
    color: #555;
  }
  @bottom-right {
    content: "Page " counter(page) " of " counter(pages);
    font-family: "Liberation Sans", "DejaVu Sans", sans-serif;
    font-size: 7.0pt;
    color: #555;
  }
}
body {
  font-family: "Liberation Serif", "DejaVu Serif", Georgia, serif;
  font-size: 9.5pt;
  line-height: 1.42;
  color: #1a1a1a;
}
h1 {
  font-family: "Liberation Sans", "DejaVu Sans", sans-serif;
  font-size: 13.0pt;
  color: #0B1F3A;
  border-bottom: 1.5px solid #0B1F3A;
  padding-bottom: 3px;
  margin-top: 15px;
  margin-bottom: 7px;
  page-break-after: avoid;
}
h1.doc-title {
  font-size: 15.6pt;
  border-bottom: 2.5px solid #0B1F3A;
  padding-bottom: 6px;
  margin-top: 0;
  margin-bottom: 9px;
}
h2 {
  font-family: "Liberation Sans", "DejaVu Sans", sans-serif;
  font-size: 10.8pt;
  color: #163A5F;
  margin-top: 12px;
  margin-bottom: 5px;
  page-break-after: avoid;
}
h3 {
  font-family: "Liberation Sans", "DejaVu Sans", sans-serif;
  font-size: 9.8pt;
  color: #244C75;
  margin-top: 9px;
  margin-bottom: 4px;
  page-break-after: avoid;
}
p {
  margin: 0 0 6.5px 0;
  text-align: justify;
}
ul, ol {
  margin: 4px 0 7px 0;
  padding-left: 20px;
}
li { margin-bottom: 3px; }
code {
  font-family: "Liberation Mono", "DejaVu Sans Mono", monospace;
  font-size: 8.1pt;
  background: #f3f5f8;
  padding: 1px 3px;
  border-radius: 2px;
}
table {
  width: 100%;
  border-collapse: collapse;
  margin: 8px 0 10px 0;
  font-size: 7.7pt;
  line-height: 1.28;
  page-break-inside: auto;
}
thead { display: table-header-group; }
tr { page-break-inside: avoid; }
th {
  background: #0B1F3A;
  color: #ffffff;
  font-family: "Liberation Sans", "DejaVu Sans", sans-serif;
  font-weight: bold;
  text-align: left;
  padding: 4.5px 5.5px;
  border: 1px solid #0B1F3A;
}
td {
  padding: 3.8px 5.5px;
  border: 1px solid #d0d7de;
  vertical-align: top;
}
tbody tr:nth-child(even) { background: #f7f9fc; }
.fig-box {
  margin: 10px 0 12px 0;
  padding: 7px 9px;
  border: 1px solid #d0d7de;
  border-radius: 4px;
  background: #ffffff;
  page-break-inside: avoid;
  text-align: center;
}
.fig-box img {
  max-width: 100%;
  max-height: 4.4in;
  height: auto;
  display: block;
  margin: 0 auto 6px auto;
}
.fig-caption {
  font-family: "Liberation Sans", "DejaVu Sans", sans-serif;
  font-size: 8.0pt;
  line-height: 1.34;
  color: #333333;
  text-align: left;
}
hr { border: none; border-top: 1px solid #ccd4dd; margin: 9px 0; }
p.meta { text-align: left; line-height: 1.5; margin-bottom: 7px; }
table.keep-together { page-break-inside: avoid; }
td.nowrap, th.nowrap { white-space: nowrap; }
"""

def unescape_md_slashes(s: str) -> str:
    return re.sub(r"\\([\.\-\[\]_><~*#()+\$])", r"\1", s)

def fmt_inline(s: str) -> str:
    s = unescape_md_slashes(s)
    s = html.escape(s, quote=False)
    s = re.sub(r"`([^`]+)`", r"<code>\1</code>", s)
    s = re.sub(r"\*\*\*(.+?)\*\*\*", r"<strong><em>\1</em></strong>", s)
    s = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", s)
    s = re.sub(r"(?<!\w)\*([^*]+?)\*(?!\w)", r"<em>\1</em>", s)
    s = re.sub(r"\[([^\]]+)\]\((https?://[^)]+)\)", r'<a href="\2" style="color:#163A5F;">\1</a>', s)
    return s

def fig_html(img_path: Path, caption: str) -> str:
    b64 = base64.b64encode(img_path.read_bytes()).decode("ascii")
    mime = "image/png" if img_path.suffix.lower() == ".png" else "image/svg+xml"
    return (
        f'<div class="fig-box">'
        f'<img src="data:{mime};base64,{b64}" alt="figure" />'
        f'<div class="fig-caption">{caption}</div>'
        f'</div>'
    )

FIGURE_INJECTIONS = [
    (
        "## 1.2 DerSimonian",
        FIG / "fig2_cohort_sample_architecture.png",
        "<strong>Figure 1. De-confounded cohort architecture (31 cohorts, n = 6,694 samples).</strong> Sample counts across 17 verified NCBI GEO cohorts (12 microarray, 5 RNA-seq) and 14 GTEx v8 RNA-seq tissues after excluding GSE52237, donor-averaging GSE11882, and adult-restricting GSE96750.",
    ),
    (
        "## 2.2 Top 15 Cross-Platform",
        FIG / "fig1_volcano_random_effects.png",
        "<strong>Figure 2. Random-effects meta-analysis volcano plot across 22,746 tested genes (k ≥ 10 cohorts).</strong> Pooled DerSimonian–Laird Fisher's z versus −log10(q_BH), highlighting the 2,882 BH-significant genes (q ≤ 0.05) and top cross-platform consensus markers.",
    ),
    (
        "## 3.3 Pathway Enrichment",
        FIG / "fig3_cross_platform_concordance.png",
        "<strong>Figure 3. Gene-level cross-platform concordance (GEO vs. GTEx v8).</strong> Pooled Fisher's z across all 20,208 paired genes (Pearson r = 0.2853, Spearman ρ = 0.3984) and the 698-gene sex-locus-purged consensus panel (r = 0.9307).",
    ),
    (
        "### 3.3.2 I² Heterogeneity Stratification",
        FIG / "fig4_pathway_enrichment_dotplot.png",
        "<strong>Figure 4. Pathway enrichment across MSigDB Hallmark 2020, Reactome 2022, and GO Biological Process 2023 (300 DPI).</strong> Top row (A–C): descriptive one-sided ORA of the pre-selected 698-gene panel (206 up, 492 down) against the 22,746-gene background, strictly sorted by p-value. Bottom row (D–F): two-sided competitive Mann–Whitney U rank enrichment on 31-cohort DerSimonian–Laird meta_z. Reported q-values assume gene independence; see Section 3.3.3 for gene-correlation VIF sensitivity.",
    ),
    (
        "### 3.3.3 1,000-Permutation Independence-Null Controls",
        FIG / "fig5_heterogeneity_I2_stratification.png",
        "<strong>Figure 5. I² heterogeneity stratification of pathway enrichment (300 DPI).</strong> (A) I² distribution of all 22,746 tested genes and 2,882 BH-significant genes. (B) ORA hits by I² stratum; zero hits in the 188 low-I² (&lt;25%) significant genes are primarily explained by low cohort coverage (median 13 vs. 29 cohorts) and sparse annotation (29.8% vs. 68.6%; 99.5%–100% zero-enrichment in matched draws). (C) Competitive MWU on −I². (D–F) Strictly p-sorted top 5 ORA terms per library in high-I² up, high-I² down, and low-I² strata.",
    ),
    (
        "# 4\\. Pillar 4",
        FIG / "fig6_permutation_loco_concordance.png",
        "<strong>Figure 6. Independence-null permutation controls, LOCO stability, and GEO vs. GTEx cross-platform concordance (300 DPI).</strong> (A–B) 1,000-permutation independence-null max |z| and significant-set counts vs. observed (any-hit FPR 1.4–1.9% ORA, 1.9–4.3% MWU). (C) Leave-one-cohort-out retention across all 31 re-pooled DerSimonian–Laird runs (min set-level Spearman ρ ≥ 0.9868). (D) Cross-platform concordance between GEO (17 cohorts: 12 microarray, 5 RNA-seq) and GTEx v8 (RNA-seq, 14 tissues): 728 / 1,517 full-analysis significant sets concordant at q ≤ 0.05 with the same sign in both arms.",
    ),
]

def md_to_html(md_text: str) -> str:
    lines = md_text.splitlines()
    out = []
    used = set()
    first_h1 = True
    i = 0
    n = len(lines)

    def check_inject(line_str: str):
        for idx, (anchor, img_p, cap) in enumerate(FIGURE_INJECTIONS):
            if idx not in used and anchor and (anchor in line_str or unescape_md_slashes(anchor) in unescape_md_slashes(line_str)):
                out.append(fig_html(img_p, cap))
                used.add(idx)

    while i < n:
        raw = lines[i]
        stripped = raw.strip()
        check_inject(raw)
        if not stripped:
            i += 1
            continue
        if stripped in ("---", "***", "___"):
            out.append("<hr/>")
            i += 1
            continue
        m = re.match(r"^(#{1,3})\s+(.*)$", stripped)
        if m:
            lvl = len(m.group(1))
            text = fmt_inline(m.group(2).strip())
            if lvl == 1 and first_h1:
                out.append(f'<h1 class="doc-title">{text}</h1>')
                first_h1 = False
            else:
                out.append(f"<h{lvl}>{text}</h{lvl}>")
            i += 1
            continue
        if "|" in stripped and i + 1 < n and re.match(r"^\s*\|?[\s:\-\|]+\|?\s*$", lines[i + 1]):
            def split_row(r: str):
                r = r.strip()
                if r.startswith("|"):
                    r = r[1:]
                if r.endswith("|"):
                    r = r[:-1]
                return [c.strip() for c in r.split("|")]
            headers = split_row(lines[i])
            i += 2
            rows = []
            while i < n and "|" in lines[i] and lines[i].strip():
                rows.append(split_row(lines[i]))
                i += 1
            keep = bool(out) and "Table 3.1." in out[-1]
            tbl = ['<table class="keep-together">' if keep else "<table>", "<thead><tr>"]
            for h in headers:
                tbl.append(f"<th>{fmt_inline(h)}</th>")
            tbl.append("</tr></thead><tbody>")
            for r in rows:
                tbl.append("<tr>")
                for c in r:
                    nowrap = ' class="nowrap"' if re.match(r"^(Up|Down) \(", c) else ""
                    tbl.append(f"<td{nowrap}>{fmt_inline(c)}</td>")
                tbl.append("</tr>")
            tbl.append("</tbody></table>")
            out.append("".join(tbl))
            continue
        if re.match(r"^([\-\*•])\s+", stripped):
            items = []
            while i < n and re.match(r"^([\-\*•])\s+", lines[i].strip()):
                item_txt = re.sub(r"^([\-\*•])\s+", "", lines[i].strip())
                items.append(f"<li>{fmt_inline(item_txt)}</li>")
                i += 1
            out.append("<ul>" + "".join(items) + "</ul>")
            continue
        if re.match(r"^\d+\\?\.\s+", stripped):
            items = []
            while i < n and re.match(r"^\d+\\?\.\s+", lines[i].strip()):
                item_txt = re.sub(r"^\d+\\?\.\s+", "", lines[i].strip())
                items.append(f"<li>{fmt_inline(item_txt)}</li>")
                i += 1
            out.append("<ol>" + "".join(items) + "</ol>")
            continue
        para = [(stripped, raw.rstrip("\n").endswith("  "))]
        i += 1
        while i < n:
            nxt = lines[i].strip()
            if not nxt or nxt.startswith("#") or nxt in ("---", "***", "___"):
                break
            if re.match(r"^([\-\*•]|\d+\\?\.)\s+", nxt):
                break
            if "|" in nxt and i + 1 < n and re.match(r"^\s*\|?[\s:\-\|]+\|?\s*$", lines[i + 1]):
                break
            para.append((nxt, lines[i].rstrip("\n").endswith("  ")))
            i += 1
        pieces = []
        for k, (txt, hard) in enumerate(para):
            pieces.append(fmt_inline(txt))
            if k < len(para) - 1:
                pieces.append("<br/>" if hard else " ")
        cls = ' class="meta"' if para[0][0].startswith("Author:") else ""
        out.append(f"<p{cls}>{''.join(pieces)}</p>")

    assert len(used) == len(FIGURE_INJECTIONS), f"Not all figures injected: {used}"
    return f"<!DOCTYPE html><html><head><meta charset='utf-8'><style>{CSS}</style></head><body>{''.join(out)}</body></html>"

def main():
    md_text = MD_PATH.read_text(encoding="utf-8")
    html_str = md_to_html(md_text)
    weasyprint.HTML(string=html_str, base_url=str(ROOT)).write_pdf(str(PDF_PATH))
    print(f"Built {PDF_PATH} ({PDF_PATH.stat().st_size:,} bytes)")

if __name__ == "__main__":
    main()
