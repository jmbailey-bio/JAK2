#!/usr/bin/env python3
"""Compile JAK2_Translational_Pharmacology_Preprint.md into a publication-grade 300-DPI PDF.
Rewrites all relative repository links to public GitHub HTTPS URLs and asserts ZERO
local filesystem (file:// or user-home) URIs remain in the compiled PDF.
"""

from __future__ import annotations

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "JAK2_Translational_Pharmacology_Preprint.md"
PDF_PATH = BASE_DIR / "JAK2_Translational_Pharmacology_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

GITHUB_BLOB_BASE = "https://github.com/jmbailey-bio/JAK2/blob/main/"
PAPER_TITLE = (
    "Receptor-Scaffold Genetics, Indication-Stratified Pharmacovigilance, "
    "and Structure-Guided JH1/JH2 PROTAC Design for Oncogenic JAK2"
)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/fig1_jak2_depmap_architecture.png": (
        "Figure 1. Physical DepMap sgRNA Architecture, Receptor-Scaffold Stratification, Myeloid Co-Dependencies, "
        "and 2D-Normoxia E3-Ligase Asymmetry for Human JAK2 (DepMap 24Q4 N = 1,178; Open Targets 26.12 N = 1,361; "
        "1,160 Documented Broad 24Q4 PatientID Donors + 150 Post-24Q4 Model-ID Fallbacks = 1,310 Clusters). "
        "(A) GRCh38 exon map of canonical JAK2 (ENST00000381652, Exons 3–25) showing 12/13 (92.3%) physical "
        "protospacers (Avana 4, KY 5, Humagne 4) cut exons 3–11 upstream of V617F (Exon 14; 8 FERM, 2 FERM–SH2 "
        "linker, 0 SH2, 2 SH2–JH2 linker by UniProt O60674), 0/13 cut JH1 (Exons 19–25), and 0/9 Avana/KY guides "
        "reach PCM1–JAK2 junctions in Avana-screened Mac-2A (Exon 17 chr9:5,080,229 and dominant Exon 18 "
        "chr9:5,080,533; 1/4 Humagne cuts Exon 17 only). (B) CSF2RB versus JAK2 Chronos across myeloid (n = 42) "
        "and Hodgkin lymphoma (n = 3) models, resolving CSF2RB-dependent WT AML (5/6 essential, donor median "
        "−0.8991, q = 1.99 × 10⁻¹⁰ vs. measured WT diploid solid reference; 4/5 cultured in exogenous GM-CSF/G-CSF "
        "media), V617F donor collapse of HEL (−0.6180) and HEL 92.1.7 (−0.0635, PT-q4K2cp; CN_MPL = 4), and JAK1 "
        "dominance in L-1236 (−0.9501 vs. JAK2 −0.4183). (C) Myeloid co-dependency axis (CSF2RB r = +0.81, JAK1 "
        "+0.54, CCND2 +0.54, BCL2L1 +0.51) and CRBN (0/8 essential) versus VHL (4/8 essential, Wilcoxon p = 0.0156; "
        "caveated for 2D-normoxia HIF1α stabilization)."
    ),
    "figures/fig2_jak2_transcriptomics_cellgemma.png": (
        "Figure 2. Six-Cohort Human Bulk RNA-seq Atlas (17 Contrasts, 84 Unique Profiles) and Verbatim Empirical "
        "Calibration of All Five Zero-Shot CellGemma Runs. (A) Empirical log2FC heatmap (TwoSlopeNorm vcenter = "
        "0.0; 13 of 17 contrasts shown) contrasting donor-deduplicated primary PV CD34+ HSCs (GSE145802; 14 PV vs. "
        "7 control libraries; CISH +2.9, PIM1 +1.7, MYC +1.3, CD274 +1.1) against acute inhibition in HEL "
        "(GSE229712; JAK1-only itacitinib yields 0 nominal DEGs), time-matched SET-2 4 h ruxolitinib vs. 4 h DMSO "
        "(GSE69827; 78 FDR DEGs; DUSP6 −3.3, CISH −2.5, PIM1 −2.3, BCL2L1 −1.2), unmatched 48 h* sensitivity "
        "(48 h drug vs. 4 h DMSO), divergent persistence in SET-2 (BCL2L1 +0.4, CD274 +0.5; PIM1 −1.3, DUSP6 −3.2) "
        "and HEL (GSE190517; CCND2 +1.1, DUSP6 +0.9 trend, BCL2L1 −0.7), MHH-CALL4 CHZ868 vs. ruxolitinib "
        "(GSE102534), and 9p24.1 PD-L1/PD-L2 collapse in Karpas-1106P (GSE351196; PDCD1LG2 −1.6, CD274 −1.0). "
        "(B) Directional DEG concordance of all five archived CellGemma runs (28.5%–31.3% upregulated structural "
        "ribosomal subunits) after NoRibo ablation: on time-matched SET-2 4 h, ruxolitinib is null (47%, p = 0.675) "
        "while fedratinib (34%), momelotinib (37%), KO (25%), and PROTAC (23%) are anti-concordant (p ≤ 0.034); on "
        "SET-2 48 h* and MHH CHZ868, 4 of 5 runs show severe anti-concordance (22%–35%, p ≤ 6.83 × 10⁻⁵; 16%–30%, "
        "p ≤ 3.11 × 10⁻⁵) while momelotinib trends low (43%, p = 0.072; 41%, p = 0.084)."
    ),
    "figures/fig3_jak2_faers_safety.png": (
        "Figure 3. 27-Quarter Primary-Source FDA FAERS Disproportionality (2020Q1–2026Q3, N = 9,779,939 Surviving "
        "Cases; 60,429 DELET Purged; ROLE_COD = DN Excluded), Concomitant Co-Exposures with Negative Controls, and "
        "2026 Route-Coding Artifact Audit. (A) Log-scale purified MPN-restricted ROR (95% CI; N = 30,885 MPN "
        "background) comparing oral JAKAFI (N = 22,535), INREBIC (N = 959), VONJO (N = 2,402), and OJJAARA "
        "(N = 1,002), separating fedratinib Wernicke/encephalopathy (ROR 8.04; exact Wernicke PT OR 141.87), "
        "ruxolitinib zoster/opportunistic infection (ROR 5.45) and purified NMSC excluding melanoma (ROR 3.83), "
        "pacritinib strict diarrhea (ROR 6.18), momelotinib neuropathy (ROR 3.41), strict named withdrawal PTs "
        "excluding splenomegaly (ruxolitinib ROR 1.88, 0.34%), and anemia/transfusion. (B) Oral MPN JAKAFI "
        "co-exposure ORs with signed THER deltas showing fluconazole (+200 d), pure azole (+190 d), broad CYP3A4i "
        "(+193 d), and anticoagulant (+88 d) associations alongside non-null levothyroxine/statin anemia (OR 1.45–1.62) "
        "and bleeding (OR 1.41) controls and null statin thrombocytopenia (OR 1.05). (C) Annual FAERS trajectories "
        "(*22,534 of 22,535 oral MPN JAKAFI cases fall in 2020–2026; 1 pre-2020 fda_dt record) exposing 3,531 oral "
        "JAKAFI reports miscoded route='TOPICAL' (3,362 in 2026Q1–Q3) versus steady topical ruxolitinib (N = 3,833; 3,504 explicit OPZELURA)."
    ),
    "figures/fig4_jak2_structure_protac.png": (
        "Figure 4. 18-Crystal Atomic-Resolution Human JAK2 Structural Atlas (1.30–2.65 Å, Biological Assembly 1) "
        "and Offline RDKit Benchmarking of Untested Dual-Domain PROTAC Blueprints. (A) Top exit-atom 160-point "
        "Fibonacci Shrake–Rupley SASA comparing deposited Biological Assembly 1 host monomers (filled circles) "
        "against dynamic-box gemmi space-group symmetry-mate plus NCS crystal lattices (open squares), exposing "
        "packing burial on 7F7W (−76.5 Å²), 8BPV (−37.0 Å²), 8BXH (−20.6 Å²), 7TEU (−15.1 Å²), 6WTQ (−13.6 Å²), "
        "and 6VNE Assembly 1 (−9.8 Å²) while confirming open Type II (7TEU, 60.4 Å²) and pan-JH2 (6G3C, 36.2 Å²; "
        "8B9E, 30.2 Å²) exit channels. (B) RDKit TPSA versus Crippen cLogP chemical space across six references "
        "and six untested computational PROTAC blueprints (JAK2-DEG-1..6; 0 PAINS, 0 unassigned stereo, 16/16 "
        "unit tests including exact crystallized warhead connectivity). (C1–C4) Horizontal PCA-aligned, uniform-"
        "scale single-pass MolDraw2DCairo 2D structures (high-contrast black heteroatoms over Warhead blue, Linker "
        "amber, and E3 emerald halos) with verified InChIKeys for JAK2-DEG-2 (6VNE Assembly 1 CRBN; BasN = 0), "
        "JAK2-DEG-3 (7TEU exact 42-atom I6C Type II CRBN), JAK2-DEG-5 (pan-JH2 6G3C tool CRBN; BasN = 0, MW "
        "749 Da), and JAK2-DEG-6 (pan-JH2 8B9E tool VHL)."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    cap = cap.replace("JAK2-DEG-1..6", '<span class="ci-nowrap">JAK2&#8209;DEG&#8209;1..6</span>')
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="width:100%;max-height:{max_h_in}in;object-fit:contain;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    reps = [
        (
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>fig1_jak2_depmap_architecture\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig1_jak2_depmap_architecture.png", 4.60),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>fig2_jak2_transcriptomics_cellgemma\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig2_jak2_transcriptomics_cellgemma.png", 4.25),
        ),
        (
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>fig3_jak2_faers_safety\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig3_jak2_faers_safety.png", 5.15),
        ),
        (
            r"<p><em>\(See <strong>Figure 4</strong>, <a[^>]*>fig4_jak2_structure_protac\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig4_jak2_structure_protac.png", 6.10),
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"
    return html


def rewrite_relative_links_to_github(html: str) -> str:
    def _repl(m: re.Match[str]) -> str:
        href = m.group(1).strip()
        if href.startswith(("http://", "https://", "mailto:", "#")):
            return f'href="{href}"'
        cleaned = href.lstrip("./")
        return f'href="{GITHUB_BLOB_BASE}{cleaned}"'

    return re.sub(r'href="([^"]+)"', _repl, html)


def postprocess_html(html: str) -> str:
    html = rewrite_relative_links_to_github(html)
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>(\*?Note:|\*?Source:)", r'<p class="table-footnote"><em>\1', html)
    html = re.sub(r"(<h2>Data &amp; Code Availability</h2>\s*)<p>", r'\1<p class="left-p">', html, count=1)
    html = re.sub(r'(<p class="left-p">.*?</p>\s*)<ul>', r'\1<ul class="data-list">', html, count=1, flags=re.DOTALL)
    html = re.sub(r"(<h2>References</h2>\s*)<ol>", r'\1<ol class="refs-list">', html, count=1)

    idx = [0]

    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'

    html = re.sub(r"<table>", repl_tbl, html)

    # Keep numeric exponents, CIs, units, and p/q expressions cleanly non-wrapping
    html = re.sub(r"(\d)\s+(Å²|Å|Da|nM|µM|bp|h\b)", r"\1&nbsp;\2", html)
    html = re.sub(r"\b(ROR|OR)\s+(<strong>)?(\d)", r"\1&nbsp;\2\3", html)
    html = html.replace("× 10", "×&nbsp;10")
    html = re.sub(r"\((<em>[Nnpqr]</em>|[Nnpqr])\s*=\s*([^);]{1,20})\)", r'<span class="ci-nowrap">(\1&nbsp;=&nbsp;\2)</span>', html)
    html = re.sub(r"(≥|≤|&lt;|&gt;)\s+(\d)", r"\1&nbsp;\2", html)
    html = re.sub(r"\[(\d[\d,.]*[–-]\d[\d,.]*)\]", r'<span class="ci-nowrap">[\1]</span>', html)
    html = re.sub(r"(\d[\d,]*)\s+\((\d+\.\d+%)\)", r'<span class="ci-nowrap">\1&nbsp;(\2)</span>', html)
    html = html.replace("JAK2-DEG-", "JAK2&#8209;DEG&#8209;")
    html = html.replace("REF-", "REF&#8209;")
    return html


CSS = """
@page {
  size: letter;
  margin: 0.36in 0.44in 0.40in 0.44in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 7.8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 7.45pt;
  line-height: 1.20;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 11.8pt;
  line-height: 1.20;
  color: #0f172a;
  margin: 0 0 4.5pt 0;
  padding-bottom: 3.5pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 9.5pt;
  color: #0f172a;
  margin: 6.2pt 0 2.6pt 0;
  padding-bottom: 1.4pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 8.5pt;
  color: #1e3a8a;
  margin: 4.8pt 0 1.8pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 3.0pt 0; text-align: justify; hyphens: auto; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.30; font-size: 7.8pt; }
p.left-p { text-align: left; hyphens: none; }
p.table-title { margin: 4.8pt 0 1.8pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; }
p.table-footnote { font-size: 6.60pt; line-height: 1.18; color: #334155; text-align: left; hyphens: none; margin: -2.4pt 0 4.2pt 0; break-before: avoid; page-break-before: avoid; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 4.0pt 0; }
ul, ol { margin: 1.8pt 0 3.4pt 0; padding-left: 14pt; }
li { margin-bottom: 1.4pt; text-align: justify; hyphens: auto; }
ul.data-list li { text-align: left; hyphens: none; font-size: 7.0pt; margin-bottom: 1.0pt; }
ol.refs-list {
  column-count: 2;
  column-gap: 12pt;
  font-size: 5.65pt;
  line-height: 1.10;
  margin-top: 1.4pt;
  padding-left: 13pt;
}
ol.refs-list li {
  margin-bottom: 0.35pt;
  text-align: left;
  hyphens: none;
  break-inside: avoid;
  page-break-inside: avoid;
}
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 6.8pt;
  background: #f1f5f9;
  padding: 0.2pt 1.2pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
  -webkit-hyphens: none;
}
code.nowrap, span.ci-nowrap {
  white-space: nowrap;
  overflow-wrap: normal;
  hyphens: none;
}
a { color: #1d4ed8; text-decoration: none; hyphens: none; }
table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 2.6pt 0 5.6pt 0;
  font-size: 6.05pt;
  line-height: 1.20;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 2.0pt 2.2pt;
  border-top: 1.1pt solid #334155;
  border-bottom: 0.8pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl td {
  padding: 1.75pt 2.2pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }
table.tbl td em { white-space: nowrap; }

/* Table 1: DepMap 8 cols */
table.tbl-1 th:nth-child(1) { width: 25.0%; }
table.tbl-1 th:nth-child(2), table.tbl-1 td:nth-child(2) { width: 10.5%; text-align: center; }
table.tbl-1 th:nth-child(3), table.tbl-1 td:nth-child(3) { width: 11.5%; text-align: center; }
table.tbl-1 th:nth-child(4), table.tbl-1 td:nth-child(4) { width: 10.0%; text-align: center; }
table.tbl-1 th:nth-child(5), table.tbl-1 td:nth-child(5) { width: 10.0%; text-align: center; }
table.tbl-1 th:nth-child(6), table.tbl-1 td:nth-child(6) { width: 10.0%; text-align: center; }
table.tbl-1 th:nth-child(7), table.tbl-1 td:nth-child(7) { width: 13.0%; text-align: center; }
table.tbl-1 th:nth-child(8), table.tbl-1 td:nth-child(8) { width: 10.0%; text-align: center; }

/* Table 2: GEO 9 cols */
table.tbl-2 { font-size: 5.85pt; line-height: 1.26; }
table.tbl-2 th, table.tbl-2 td { padding: 2.35pt 2.2pt; }
table.tbl-2 th:nth-child(1) { width: 16.5%; }
table.tbl-2 th:nth-child(2) { width: 24.5%; }
table.tbl-2 th:nth-child(3), table.tbl-2 td:nth-child(3) { width: 7.5%; text-align: center; }
table.tbl-2 th:nth-child(4), table.tbl-2 td:nth-child(4) { width: 16.5%; text-align: center; }
table.tbl-2 th:nth-child(5), table.tbl-2 td:nth-child(5) { width: 7.0%; text-align: center; }
table.tbl-2 th:nth-child(6), table.tbl-2 td:nth-child(6) { width: 7.0%; text-align: center; }
table.tbl-2 th:nth-child(7), table.tbl-2 td:nth-child(7) { width: 7.0%; text-align: center; }
table.tbl-2 th:nth-child(8), table.tbl-2 td:nth-child(8) { width: 7.0%; text-align: center; }
table.tbl-2 th:nth-child(9), table.tbl-2 td:nth-child(9) { width: 7.0%; text-align: center; }

/* Table 3: FAERS Demographics 8 cols */
table.tbl-3 { font-size: 5.80pt; }
table.tbl-3 th:nth-child(1) { width: 18.5%; }
table.tbl-3 th:nth-child(2) { width: 16.5%; }
table.tbl-3 th:nth-child(3), table.tbl-3 td:nth-child(3) { width: 7.0%; text-align: center; }
table.tbl-3 th:nth-child(4), table.tbl-3 td:nth-child(4) { width: 9.0%; text-align: center; }
table.tbl-3 th:nth-child(5), table.tbl-3 td:nth-child(5) { width: 6.0%; text-align: center; }
table.tbl-3 th:nth-child(6), table.tbl-3 td:nth-child(6) { width: 6.5%; text-align: center; }
table.tbl-3 th:nth-child(7), table.tbl-3 td:nth-child(7) { width: 6.5%; text-align: center; }
table.tbl-3 th:nth-child(8) { width: 30.0%; }

/* Table 4: FAERS H2H & DDI 7 cols */
table.tbl-4 { font-size: 5.75pt; }
table.tbl-4 th:nth-child(1) { width: 21.5%; }
table.tbl-4 th:nth-child(2) { width: 12.5%; }
table.tbl-4 th:nth-child(3), table.tbl-4 td:nth-child(3) { width: 12.5%; text-align: center; }
table.tbl-4 th:nth-child(4), table.tbl-4 td:nth-child(4) { width: 13.0%; text-align: center; }
table.tbl-4 th:nth-child(5), table.tbl-4 td:nth-child(5) { width: 15.0%; text-align: center; }
table.tbl-4 th:nth-child(6), table.tbl-4 td:nth-child(6) { width: 10.0%; text-align: center; }
table.tbl-4 th:nth-child(7), table.tbl-4 td:nth-child(7) { width: 15.5%; text-align: center; }

/* Table 5: PDB 10 cols (5.55pt floor) */
table.tbl-5 { font-size: 5.60pt; }
table.tbl-5 th, table.tbl-5 td { padding: 1.7pt 1.5pt; }
table.tbl-5 th:nth-child(1) { width: 5.2%; }
table.tbl-5 th:nth-child(2) { width: 10.0%; }
table.tbl-5 th:nth-child(3) { width: 14.3%; }
table.tbl-5 th:nth-child(4), table.tbl-5 td:nth-child(4) { width: 5.2%; text-align: center; }
table.tbl-5 th:nth-child(5) { width: 11.3%; }
table.tbl-5 th:nth-child(6) { width: 13.5%; }
table.tbl-5 th:nth-child(7), table.tbl-5 td:nth-child(7) { width: 7.0%; text-align: center; }
table.tbl-5 th:nth-child(8), table.tbl-5 td:nth-child(8) { width: 14.5%; text-align: center; }
table.tbl-5 th:nth-child(9), table.tbl-5 td:nth-child(9) { width: 9.5%; text-align: center; }
table.tbl-5 th:nth-child(10), table.tbl-5 td:nth-child(10) { width: 9.5%; text-align: center; }

/* Table 6: RDKit 13 cols (5.55pt floor) */
table.tbl-6 { font-size: 5.60pt; }
table.tbl-6 th, table.tbl-6 td { padding: 1.7pt 1.3pt; }
table.tbl-6 th:nth-child(1) { width: 11.5%; }
table.tbl-6 th:nth-child(2) { width: 18.0%; }
table.tbl-6 th:nth-child(3), table.tbl-6 td:nth-child(3) { width: 5.5%; text-align: center; }
table.tbl-6 th:nth-child(4), table.tbl-6 td:nth-child(4) { width: 7.5%; text-align: center; }
table.tbl-6 th:nth-child(5), table.tbl-6 td:nth-child(5) { width: 5.5%; text-align: center; }
table.tbl-6 th:nth-child(6), table.tbl-6 td:nth-child(6) { width: 6.5%; text-align: center; }
table.tbl-6 th:nth-child(7), table.tbl-6 td:nth-child(7) { width: 7.5%; text-align: center; }
table.tbl-6 th:nth-child(8), table.tbl-6 td:nth-child(8) { width: 5.0%; text-align: center; }
table.tbl-6 th:nth-child(9), table.tbl-6 td:nth-child(9) { width: 6.0%; text-align: center; }
table.tbl-6 th:nth-child(10), table.tbl-6 td:nth-child(10) { width: 6.0%; text-align: center; }
table.tbl-6 th:nth-child(11), table.tbl-6 td:nth-child(11) { width: 5.0%; text-align: center; }
table.tbl-6 th:nth-child(12), table.tbl-6 td:nth-child(12) { width: 10.0%; text-align: center; }
table.tbl-6 th:nth-child(13), table.tbl-6 td:nth-child(13) { width: 6.0%; text-align: center; }

figure.pub-fig {
  margin: 2.8pt 0 3.8pt 0;
  padding: 2.4pt 3.4pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { width: 100%; max-width: 100%; height: auto; display: block; margin: 0 auto 2.5pt auto; }
figure.pub-fig figcaption { font-size: 6.50pt; line-height: 1.21; color: #334155; text-align: left; hyphens: none; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main() -> None:
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = inject_figures(body)
    body = postprocess_html(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f'<meta name="author" content="Jacob M. Bailey" />'
        f"<title>JAK2 Translational Pharmacology Preprint</title><style>{CSS}</style></head>"
        f"<body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
        "--disable-background-networking", "--disable-component-update",
        "--disable-default-apps", "--disable-sync", "--no-first-run",
        "--disable-extensions", "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH}", TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)

    import pymupdf
    doc = pymupdf.open(PDF_PATH)
    bad_prefixes = ("file://", "/" + "Users/", "/" + "home/", "/.cache/")
    bad_links: list[str] = []
    total_links = 0
    for pno in range(len(doc)):
        for lnk in doc[pno].get_links():
            uri = lnk.get("uri", "")
            if uri:
                total_links += 1
                if any(bp in uri for bp in bad_prefixes):
                    bad_links.append(f"p.{pno+1}: {uri}")
    if bad_links:
        doc.close()
        raise RuntimeError(f"PDF link hygiene FAILED ({len(bad_links)} local URIs): {bad_links[:5]}")

    doc.set_metadata(
        {
            "title": PAPER_TITLE,
            "author": "Jacob M. Bailey (ORCID: 0009-0000-6433-5772)",
            "subject": "Translational Pharmacology of Oncogenic JAK2 (ENSG00000096968)",
            "keywords": "JAK2, V617F, ruxolitinib, fedratinib, pacritinib, momelotinib, DepMap, GEO RNA-seq, FDA FAERS, PROTAC, JH2",
        }
    )
    n_pages = len(doc)
    tmp_out = PDF_PATH.with_suffix(".tmp.pdf")
    doc.save(tmp_out, deflate=True, garbage=3)
    doc.close()
    tmp_out.replace(PDF_PATH)
    print(f"Compiled {PDF_PATH.name} ({n_pages} pages, {PDF_PATH.stat().st_size:,} bytes; {total_links} HTTPS links, 0 local URIs)")


if __name__ == "__main__":
    main()
