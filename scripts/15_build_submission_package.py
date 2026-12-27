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
from openpyxl.styles import Font, Alignment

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


def write_xlsx(filename, sheets):
    wb = openpyxl.Workbook(write_only=True)
    used = set()
    for title, data in sheets:
        if not data:
            continue
        ws = wb.create_sheet(title=clean_sheet_title(title))
        hdr = [str(x)[:200] for x in data[0]]
        ws.append(hdr)
        for row in data[1:]:
            out = []
            for x in row[:len(hdr)]:
                if x is None:
                    out.append("")
                else:
                    try:
                        v = float(x)
                        out.append(int(v) if v.is_integer() and "." not in str(x) and "e" not in str(x).lower() else v)
                    except (ValueError, TypeError):
                        s = str(x)
                        out.append(s[:32000])
            ws.append(out)
    wb.save(OUT / filename)


def make_tables():
    write_xlsx("S1_Table.xlsx", [("Sample_index", read_tsv("samples.tsv"))])
    write_xlsx("S2_Table.xlsx", [
        ("Meta_DEG", read_tsv("rna_meta_deg.tsv")),
        ("Cohort_DEG", read_tsv("rna_cohort_deg.tsv")),
    ])
    write_xlsx("S3_Table.xlsx", [("GSE51808_case_vs_control", read_tsv("rna_case_vs_control.tsv"))])
    write_xlsx("S4_Table.xlsx", [("Proteome_DEG", read_tsv("prot_deg.tsv"))])
    write_xlsx("S5_Table.xlsx", [
        ("Pathway_stratification", read_tsv("pathway_discordance.tsv")),
        ("Pathway_enrichment", read_tsv("pathway_enrichment.tsv")),
    ])
    write_xlsx("S6_Table.xlsx", [
        ("Random_effects", read_tsv("rna_meta_random.tsv")),
        ("Bootstrap_CI", read_tsv("rna_meta_bootstrap.tsv")),
        ("LOO_summary", read_tsv("loo_sensitivity.tsv")),
        ("LOO_neutrophil_genes", read_tsv("loo_neutrophil_genes.tsv")),
        ("ROC", read_tsv("p1_roc.tsv")),
        ("Calibration", read_tsv("p1_calibration.tsv")),
        ("Decision_curve", read_tsv("p1_dca.tsv")),
    ])
    write_xlsx("S7_Table.xlsx", [("Proteome_sensitivity", read_tsv("prot_sensitivity.tsv"))])
    p01 = json.loads((BASE / "out" / "p0p1_enhancement.json").read_text(encoding="utf-8"))
    summary = [["Key", "Value"]] + [[k, json.dumps(v, ensure_ascii=True)] for k, v in p01.items()]
    write_xlsx("S8_Table.xlsx", [
        ("Gene_directions", read_tsv("p0_neutrophil_gene_directions.tsv")),
        ("GSE51808_composition", read_tsv("p0_gse51808_composition.tsv")),
        ("GSE51808_gene_AUC", read_tsv("p0_gse51808_gene_auc.tsv")),
        ("Summary", summary),
    ])
    write_xlsx("S9_Table.xlsx", [
        ("Window_restriction", read_tsv("p1_metareg_window_genes.tsv")),
        ("Metaregression", read_tsv("p1_metareg_covariates.tsv")),
        ("LOO_random_effects", read_tsv("p1_loo_random_neutrophil.tsv")),
    ])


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


if __name__ == "__main__":
    make_strobe()
    make_cover()
    make_tables()
    make_figures()
    print("BUILT", OUT)
    for p in sorted(OUT.iterdir()):
        print(" ", p.name, f"{p.stat().st_size/1e6:.3f} MB")
