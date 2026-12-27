# -*- coding: utf-8 -*-
"""Assemble the PLOS NTD submission package (journal-required files only)."""
import csv
import json
import re
import shutil
from pathlib import Path

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt, Inches
import openpyxl
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Alignment, Border, Font, Side

BASE = Path(r"E:\2027all\2027paper\PNTD_纯计算选题盘点\analysis")
OUT = Path(r"E:\2027all\2027paper\yin_paper\投稿整理_PNTD登革热跨队列_20261227")
OUT.mkdir(parents=True, exist_ok=True)
FIG = BASE / "out" / "figures"


def set_font(run, size=10, bold=False):
    run.font.name = "Times New Roman"
    run.font.size = Pt(size)
    run.bold = bold
    rpr = run._element.get_or_add_rPr()
    rf = rpr.find(qn("w:rFonts"))
    if rf is None:
        rf = OxmlElement("w:rFonts")
        rpr.insert(0, rf)
    for a in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
        rf.set(qn(a), "Times New Roman")


def set_cell_border(cell, **kwargs):
    tcPr = cell._tc.get_or_add_tcPr()
    tcBorders = tcPr.find(qn("w:tcBorders"))
    if tcBorders is None:
        tcBorders = OxmlElement("w:tcBorders")
        tcPr.append(tcBorders)
    for edge in ("top", "bottom", "left", "right", "insideH", "insideV"):
        if edge in kwargs:
            el = tcBorders.find(qn("w:" + edge))
            if el is None:
                el = OxmlElement("w:" + edge)
                tcBorders.append(el)
            spec = kwargs[edge]
            if spec is None:
                el.set(qn("w:val"), "nil")
            else:
                el.set(qn("w:val"), "single")
                el.set(qn("w:sz"), str(int(spec * 8)))
                el.set(qn("w:color"), "000000")


def init_doc():
    d = Document()
    st = d.styles["Normal"]
    st.font.name = "Times New Roman"
    st.font.size = Pt(10)
    rpr = st.element.get_or_add_rPr()
    rf = rpr.find(qn("w:rFonts"))
    if rf is None:
        rf = OxmlElement("w:rFonts")
        rpr.insert(0, rf)
    for a in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
        rf.set(qn(a), "Times New Roman")
    st.paragraph_format.line_spacing = 2.0
    st.paragraph_format.space_after = Pt(0)
    st.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.LEFT
    st.paragraph_format.first_line_indent = Pt(0)
    return d


# 1. S1 STROBE checklist (English DOCX, no Markdown, no pending notes)
def make_strobe():
    rows = []
    src = (BASE / "S1_STROBE_checklist.md").read_text(encoding="utf-8").splitlines()
    for ln in src:
        if not ln.startswith("|") or ln.startswith("|---") or ln.startswith("| Item"):
            continue
        cells = [c.strip() for c in ln.strip().strip("|").split("|")]
        if len(cells) != 4:
            continue
        if cells[0] == "20":
            cells[2] = "Addressed in the online submission form"
            cells[3] = ("Financial Disclosure form (grants Hnjg2026ZD-46 and XRC190036; "
                        "recipient L.Y.; funder roles entered per award)")
        if cells[0] == "22":
            cells[2] = "Addressed"
            cells[3] = "Data availability; public repository cited therein"
        rows.append(cells)
    assert len(rows) == 22, f"STROBE rows={len(rows)}"

    d = init_doc()
    d.paragraph_format = None
    p = d.add_paragraph()
    p.paragraph_format.line_spacing = 1.2
    set_font(p.add_run("S1 Checklist. STROBE statement — items addressed in this secondary analysis"), 11, True)

    t = d.add_table(rows=1, cols=4)
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    t.autofit = False
    widths = [Inches(0.45), Inches(2.75), Inches(1.05), Inches(2.65)]
    head = ["Item", "STROBE item", "Status", "Location in manuscript"]
    for i, h in enumerate(head):
        c = t.rows[0].cells[i]
        c.width = widths[i]
        set_cell_border(c, top=1.5, bottom=0.75, left=None, right=None)
        pp = c.paragraphs[0]
        pp.paragraph_format.line_spacing = 1.0
        pp.paragraph_format.space_after = Pt(2)
        set_font(pp.add_run(h), 9.5, True)
    for r in rows:
        cells = t.add_row().cells
        for i, val in enumerate(r):
            cells[i].width = widths[i]
            set_cell_border(cells[i], top=None, bottom=None, left=None, right=None)
            pp = cells[i].paragraphs[0]
            pp.paragraph_format.line_spacing = 1.0
            pp.paragraph_format.space_after = Pt(2)
            set_font(pp.add_run(val), 9.5, False)
    for c in t.rows[-1].cells:
        set_cell_border(c, top=None, bottom=1.5, left=None, right=None)

    p = d.add_paragraph()
    p.paragraph_format.line_spacing = 1.2
    p.paragraph_format.space_before = Pt(6)
    set_font(p.add_run(
        "Note: This is a secondary analysis of openly archived observational datasets; no new human "
        "subjects were enrolled and no ethics approval for new sample collection was required. "
        "Cohort-level ethics approvals are documented in the original publications cited in the manuscript."
    ), 9.5)
    d.save(OUT / "S1_STROBE_checklist.docx")


# 2. Cover letter (English DOCX)
def make_cover():
    txt = (BASE / "CoverLetter_draft.md").read_text(encoding="utf-8").strip()
    txt = txt.replace("**", "").replace("`", "")
    lines = [l.strip() for l in txt.splitlines()]
    d = init_doc()
    for ln in lines:
        if not ln:
            continue
        p = d.add_paragraph()
        p.paragraph_format.line_spacing = 1.5
        p.paragraph_format.space_after = Pt(6)
        set_font(p.add_run(ln), 10.5)
    d.save(OUT / "Cover_letter.docx")


# 3. Supporting tables (Excel, one file per S1-S9 Table)
def read_tsv(name):
    p = BASE / "out" / name
    with p.open(encoding="utf-8-sig", newline="") as f:
        r = csv.reader(f, delimiter="\t")
        data = list(r)
    return data


def clean_sheet_title(s):
    s = re.sub(r"[\[\]:*?/\\]", "_", s)
    return s[:31]


import xlsxwriter


def _column_specs(rows, ncols):
    """Return list of (is_numeric, number_format) for each column (clause 29③)."""
    specs = []
    for ci in range(ncols):
        vals = [r[ci] for r in rows if ci < len(r) and r[ci] not in ("", None)]
        nums = []
        for v in vals:
            try:
                nums.append((str(v), float(v)))
            except (ValueError, TypeError):
                pass
        if not vals or len(nums) < 0.8 * len(vals):
            specs.append((False, None))
            continue
        decimals = []
        sci = False
        for raw, f in nums:
            if "e" in raw.lower():
                sci = True
            if f != 0 and abs(f) < 1e-3:
                sci = True
            if "." in raw and "e" not in raw.lower():
                decimals.append(len(raw.split(".")[1].rstrip()))
        if sci:
            specs.append((True, "0.00E+00"))
        elif not decimals:
            specs.append((True, "0"))
        else:
            specs.append((True, "0." + "0" * max(1, min(8, max(decimals)))))
    return specs


def write_xlsx(filename, sheets, notes):
    """Editable Excel supplementary tables: Times New Roman, three-line grid, aligned numerics, Notes sheet."""
    path = OUT / filename
    wb = xlsxwriter.Workbook(str(path), {"constant_memory": True, "strings_to_urls": False})
    def fmt(**kw):
        base = {"font_name": "Times New Roman", "font_size": 10, "valign": "vcenter"}
        base.update(kw)
        return wb.add_format(base)
    head_l = fmt(bold=True, align="left", top=2, bottom=1)
    head_r = fmt(bold=True, align="right", top=2, bottom=1)
    body_l = fmt(align="left")
    body_l_last = fmt(align="left", bottom=2)
    num_fmts, num_fmts_last = {}, {}
    def get_num(fmtstr, last=False):
        d = num_fmts_last if last else num_fmts
        if fmtstr not in d:
            d[fmtstr] = fmt(align="right", num_format=fmtstr, bottom=2 if last else 0)
        return d[fmtstr]

    used = set()
    for title, data in sheets:
        if not data:
            continue
        name = clean_sheet_title(title)
        if name in used:
            name = name[:28] + "_" + str(len(used))
        used.add(name)
        ws = wb.add_worksheet(name)
        hdr = [str(x)[:200] for x in data[0]]
        ncols = len(hdr)
        body = []
        for row in data[1:]:
            out = []
            for x in row[:ncols]:
                if x is None:
                    out.append("")
                else:
                    try:
                        v = float(x)
                        out.append(int(v) if v.is_integer() and "." not in str(x) and "e" not in str(x).lower() else v)
                    except (ValueError, TypeError):
                        out.append(str(x)[:32000])
            body.append(out)
        specs = _column_specs(body, ncols)
        for ci, h in enumerate(hdr):
            ws.write_string(0, ci, h, head_r if specs[ci][0] else head_l)
        for ri, row in enumerate(body, start=1):
            last = (ri == len(body))
            for ci in range(ncols):
                v = row[ci] if ci < len(row) else ""
                is_num, nfmt = specs[ci]
                if is_num and isinstance(v, (int, float)):
                    ws.write_number(ri, ci, v, get_num(nfmt or "General", last))
                else:
                    ws.write_string(ri, ci, str(v), body_l_last if last else body_l)
        ws.set_column(0, ncols - 1, 14)
        ws.freeze_panes(1, 0)
    ws = wb.add_worksheet("Notes")
    note_fmt = fmt(align="left", text_wrap=True)
    for ri, line in enumerate(notes):
        ws.write_string(ri, 0, line, note_fmt)
    ws.set_column(0, 0, 120)
    wb.close()


COMMON_NOTE = (
    "Conventions: DF, dengue fever; DHF, dengue hemorrhagic fever; DSS, dengue shock syndrome; "
    "FDR, false discovery rate; q, Benjamini-Hochberg-adjusted p value; log2FC, log2 fold change; "
    "p, two-sided p value unless stated otherwise; numeric columns are right-aligned with "
    "consistent decimal or scientific notation within each column."
)

NOTES = {
    "S1_Table.xlsx": [
        "S1 Table. Unified sample index with clinical group, phase, day of illness, patient identifier, "
        "tissue, platform, pooling status and inclusion decision.",
        "GEO, Gene Expression Omnibus; GPL, GEO Platform; GSE, Gene Expression Omnibus Series; "
        "PXD, PRIDE Project accession; DIA, data-independent acquisition.",
        "One acute sample per patient was retained for the primary severe-versus-mild meta-analysis "
        "to avoid pseudoreplication; healthy controls and convalescent samples are indexed but "
        "excluded from that contrast.",
        COMMON_NOTE,
    ],
    "S2_Table.xlsx": [
        "S2 Table. Cohort-level Welch differential expression and inverse-variance fixed-effect "
        "meta-analysis of severe (DHF/DSS) versus mild (DF) dengue.",
        "Meta_DEG: 15,950 jointly tested genes with log2FC, standard error (se), z statistic, "
        "two-sided p and Benjamini-Hochberg q. Cohort_DEG: per-cohort Welch estimates "
        "(n_num, n_den, number of collapsed probes).",
        COMMON_NOTE,
    ],
    "S3_Table.xlsx": [
        "S3 Table. GSE51808 acute dengue cases (DF and DHF) versus healthy controls, "
        "calculated by Welch two-sample t-test on log2 expression.",
        "contrast identifies the comparison; n_probes is the number of collapsed probes per gene.",
        COMMON_NOTE,
    ],
    "S4_Table.xlsx": [
        "S4 Table. PXD052720 serum proteome differential abundance (19 dengue cases versus "
        "11 healthy controls) after UniProt accession-to-gene mapping and missingness filtering.",
        "missing_frac, fraction of assays with missing intensity; n_accessions, number of UniProt "
        "accessions mapped to the gene; secreted/membrane flags derive from UniProt subcellular "
        "localization; Mann-Whitney p and Benjamini-Hochberg q are reported.",
        COMMON_NOTE,
    ],
    "S5_Table.xlsx": [
        "S5 Table. Pathway-level permutation stratification and hypergeometric enrichment for "
        "KEGG 2021 and Reactome 2022 gene sets.",
        "Pathway_stratification reports competitive permutation p, median effect and absolute "
        "relative effect in the transcriptome and proteome layers; Pathway_enrichment reports "
        "hypergeometric overlap p, q and direction (up/down) for transcript-only and "
        "protein-only pathways; BH, Benjamini-Hochberg.",
        COMMON_NOTE,
    ],
    "S6_Table.xlsx": [
        "S6 Table. Random-effects meta-analysis, leave-one-cohort-out estimates, stratified "
        "bootstrap intervals, ROC coordinates, calibration bins and decision-curve net benefits.",
        "Random_effects: DerSimonian-Laird tau2, I2 (percentage of variance due to heterogeneity), "
        "RE log2FC and q. Bootstrap_CI: 1,000 cohort-stratified patient bootstrap replicates. "
        "LOO: leave-one-cohort-out fixed-effect re-estimation. ROC: false-positive rate and "
        "sensitivity. Calibration: five predicted-probability quantile bins, Hosmer-Lemeshow "
        "chi-square (HL p). Decision_curve: threshold probability, net benefit of the neutrophil "
        "score, treat-all and treat-none strategies; AUC, area under the ROC curve; CI, "
        "confidence interval.",
        COMMON_NOTE,
    ],
    "S7_Table.xlsx": [
        "S7 Table. Secretory-restricted and specimen-composition-adjusted serum proteome sensitivity.",
        "secreted, UniProt-derived secretory annotation; residual_marker, curated platelet, "
        "leukocyte or erythrocyte residual marker; log2FC_full, original case-versus-control "
        "estimate; log2FC_all_adj, estimate adjusted for all three residual-proxy scores; "
        "log2FC_sec and log2FC_clean, secreted-only and secreted non-residual subsets; "
        "q, Benjamini-Hochberg-adjusted p value.",
        COMMON_NOTE,
    ],
    "S8_Table.xlsx": [
        "S8 Table. Exploratory post hoc per-gene direction across cohorts, GSE51808 score "
        "distribution and composition-sensitivity AUCs (hypothesis-generating only).",
        "Gene_directions: per-cohort severe-versus-mild log2FC and q for the 11 leading "
        "neutrophil genes. GSE51808_composition: within-cohort z-scored module score "
        "(mean, SD, 95% CI, n) by clinical group. GSE51808_gene_AUC: DeLong AUC (95% CI) "
        "for each gene in the primary DHF-versus-DF contrast. Summary: exact numeric results "
        "of the exploratory analysis in JSON format.",
        COMMON_NOTE,
    ],
    "S9_Table.xlsx": [
        "S9 Table. Exploratory post hoc sampling-window restriction, univariate "
        "random-effects metaregression and leave-one-cohort-out random-effects re-testing.",
        "Window_restriction: acute day 0-6 window versus baseline estimates (base_RE_q, "
        "base_I2, base_tau2). Metaregression: DerSimonian-Laird univariate cohort-level "
        "covariates at k = 3 cohorts, with explained Cochran Q and residual I2; covariates "
        "are collinear with cohort identity, so decomposition is descriptive rather than "
        "causal. LOO_random_effects: leave-one-cohort-out random-effects estimates; "
        "k, number of cohorts; df, residual degrees of freedom.",
        COMMON_NOTE,
    ],
}


def make_tables():
    write_xlsx("S1_Table.xlsx", [("Sample_index", read_tsv("samples.tsv"))], NOTES["S1_Table.xlsx"])
    write_xlsx("S2_Table.xlsx", [
        ("Meta_DEG", read_tsv("rna_meta_deg.tsv")),
        ("Cohort_DEG", read_tsv("rna_cohort_deg.tsv")),
    ], NOTES["S2_Table.xlsx"])
    write_xlsx("S3_Table.xlsx", [("GSE51808_case_vs_control", read_tsv("rna_case_vs_control.tsv"))], NOTES["S3_Table.xlsx"])
    write_xlsx("S4_Table.xlsx", [("Proteome_DEG", read_tsv("prot_deg.tsv"))], NOTES["S4_Table.xlsx"])
    write_xlsx("S5_Table.xlsx", [
        ("Pathway_stratification", read_tsv("pathway_discordance.tsv")),
        ("Pathway_enrichment", read_tsv("pathway_enrichment.tsv")),
    ], NOTES["S5_Table.xlsx"])
    write_xlsx("S6_Table.xlsx", [
        ("Random_effects", read_tsv("rna_meta_random.tsv")),
        ("Bootstrap_CI", read_tsv("rna_meta_bootstrap.tsv")),
        ("LOO_summary", read_tsv("loo_sensitivity.tsv")),
        ("LOO_neutrophil_genes", read_tsv("loo_neutrophil_genes.tsv")),
        ("ROC", read_tsv("p1_roc.tsv")),
        ("Calibration", read_tsv("p1_calibration.tsv")),
        ("Decision_curve", read_tsv("p1_dca.tsv")),
    ], NOTES["S6_Table.xlsx"])
    write_xlsx("S7_Table.xlsx", [("Proteome_sensitivity", read_tsv("prot_sensitivity.tsv"))], NOTES["S7_Table.xlsx"])
    p01 = json.loads((BASE / "out" / "p0p1_enhancement.json").read_text(encoding="utf-8"))
    summary = [["Key", "Value"]] + [[k, json.dumps(v, ensure_ascii=True)] for k, v in p01.items()]
    write_xlsx("S8_Table.xlsx", [
        ("Gene_directions", read_tsv("p0_neutrophil_gene_directions.tsv")),
        ("GSE51808_composition", read_tsv("p0_gse51808_composition.tsv")),
        ("GSE51808_gene_AUC", read_tsv("p0_gse51808_gene_auc.tsv")),
        ("Summary", summary),
    ], NOTES["S8_Table.xlsx"])
    write_xlsx("S9_Table.xlsx", [
        ("Window_restriction", read_tsv("p1_metareg_window_genes.tsv")),
        ("Metaregression", read_tsv("p1_metareg_covariates.tsv")),
        ("LOO_random_effects", read_tsv("p1_loo_random_neutrophil.tsv")),
    ], NOTES["S9_Table.xlsx"])


# 4. Figures (PNG, 300 dpi)
def make_figures():
    figmap = {
        "fig1_rna_meta_volcano.png": "Fig1.png",
        "fig2_prot_volcano.png": "Fig3.png",
        "fig3_pathway_cross_omics.png": "Fig4.png",
        "fig4_immune_modules.png": "Fig2.png",
        "fig5_meta_sensitivity.png": "Fig5.png",
        "fig6_discrimination.png": "Fig6.png",
        "fig7_proteome_sensitivity.png": "Fig7.png",
        "S1_fig_exploratory_cohort_dependence.png": "S1_Fig.png",
    }
    for src, dst in figmap.items():
        shutil.copy2(FIG / src, OUT / dst)
        pdf_src = FIG / src.replace(".png", ".pdf")
        if pdf_src.exists():
            shutil.copy2(pdf_src, OUT / dst.replace(".png", ".pdf"))


if __name__ == "__main__":
    shutil.copy2(BASE / "稿件_PNTD_三作者.docx", OUT / "Manuscript_PNTD.docx")
    make_strobe()
    make_cover()
    make_tables()
    make_figures()
    print("BUILT", OUT)
    for p in sorted(OUT.iterdir()):
        print(" ", p.name, f"{p.stat().st_size/1e6:.3f} MB")
