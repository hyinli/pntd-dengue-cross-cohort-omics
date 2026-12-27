#!/usr/bin/env python3
"""Generate the submission-ready .docx from manuscript_numbered.md (python-docx fallback)."""
from __future__ import annotations

import re
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH  # noqa: F401
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

BASE = Path(__file__).resolve().parent
SRC = BASE / "manuscript_numbered.md"
OUT = BASE / "稿件_PNTD_三作者.docx"
FIG = BASE / "out" / "figures"
FIGMAP = {
    "Fig 1": FIG / "fig1_rna_meta_volcano.png",
    "Fig 2": FIG / "fig4_immune_modules.png",
    "Fig 3": FIG / "fig2_prot_volcano.png",
    "Fig 4": FIG / "fig3_pathway_cross_omics.png",
    "Fig 5": FIG / "fig5_meta_sensitivity.png",
    "Fig 6": FIG / "fig6_discrimination.png",
    "Fig 7": FIG / "fig7_proteome_sensitivity.png",
    "S1 Fig": FIG / "S1_fig_exploratory_cohort_dependence.png",
}
FONT = "Times New Roman"


def set_font(run, size=11, bold=False, color=None):
    run.font.name = FONT
    run.font.size = Pt(size)
    run.bold = bold
    if color:
        run.font.color.rgb = color
    rpr = run._element.get_or_add_rPr()
    rf = rpr.find(qn("w:rFonts"))
    if rf is None:
        rf = OxmlElement("w:rFonts")
        rpr.append(rf)
    rf.set(qn("w:ascii"), FONT)
    rf.set(qn("w:hAnsi"), FONT)


def add_rich(p, text, size=11, color=None, base_bold=False):
    for part in re.split(r"(\*\*.*?\*\*)", text):
        if not part:
            continue
        bold = base_bold
        if part.startswith("**") and part.endswith("**"):
            part = part[2:-2]
            bold = True
        set_font(p.add_run(part), size=size, bold=bold, color=color)


def three_line(table):
    tblPr = table._tbl.tblPr
    borders = tblPr.find(qn("w:tblBorders"))
    if borders is None:
        borders = OxmlElement("w:tblBorders")
        tblPr.append(borders)
    for side in ("top", "bottom", "left", "right", "insideH", "insideV"):
        el = borders.find(qn(f"w:{side}"))
        if el is None:
            el = OxmlElement(f"w:{side}")
            borders.append(el)
        el.set(qn("w:val"), "nil" if side in ("left", "right", "insideV", "insideH") else "single")
        if side in ("top", "bottom"):
            el.set(qn("w:sz"), "12")
            el.set(qn("w:color"), "000000")
    # header bottom rule
    tcPr = table.rows[0].cells[0]._tc.get_or_add_tcPr()
    cb = OxmlElement("w:tcBorders")
    bt = OxmlElement("w:bottom")
    bt.set(qn("w:val"), "single")
    bt.set(qn("w:sz"), "6")
    bt.set(qn("w:color"), "000000")
    cb.append(bt)
    tcPr.append(cb)


def main():
    doc = Document()
    st = doc.styles["Normal"]
    st.font.name = FONT
    st.font.size = Pt(11)
    st.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.LEFT
    st.paragraph_format.first_line_indent = Pt(0)
    st.paragraph_format.space_after = Pt(6)
    st.paragraph_format.line_spacing = 2.0

    # PLOS continuous line numbers and page numbers
    sectPr = doc.sections[0]._sectPr
    ln = OxmlElement("w:lnNumType")
    ln.set(qn("w:countBy"), "1")
    ln.set(qn("w:start"), "1")
    ln.set(qn("w:restart"), "continuous")
    cols = sectPr.find(qn("w:cols"))
    if cols is not None:
        sectPr.insert(list(sectPr).index(cols), ln)
    else:
        sectPr.append(ln)
    fp = doc.sections[0].footer.paragraphs[0]
    fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
    fr = fp.add_run()
    for tag, val in (("w:fldChar", "begin"), ("w:instrText", " PAGE "), ("w:fldChar", "end")):
        el = OxmlElement(tag)
        if tag == "w:fldChar":
            el.set(qn("w:fldCharType"), val)
        else:
            el.set(qn("xml:space"), "preserve")
            el.text = val
        fr._r.append(el)
    set_font(fr, size=9)

    lines = SRC.read_text(encoding="utf-8").splitlines()
    in_refs = in_legends = False
    current_table = ""
    i = n_ref = n_tbl = n_fig = 0
    while i < len(lines):
        ln = lines[i].strip()
        if not ln:
            i += 1
            continue
        if ln.startswith("## "):
            title = ln[3:].strip()
            current_table = ""
            in_refs = title == "References"
            in_legends = title == "Figure legends"
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(10)
            p.paragraph_format.space_after = Pt(4)
            add_rich(p, title, size=12, base_bold=True)
            i += 1
            continue
        if ln.startswith("### "):
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(7)
            add_rich(p, ln[4:].strip(), size=11, base_bold=True)
            i += 1
            continue
        if ln.startswith("# "):
            p = doc.add_paragraph()
            add_rich(p, ln[2:].strip(), size=16, base_bold=True)
            i += 1
            continue
        if ln.startswith("> RED-FLAG-"):
            p = doc.add_paragraph()
            add_rich(p, "TO BE CONFIRMED: " + ln[len("> RED-FLAG-"):].strip(),
                     size=9.5, color=RGBColor(0xC0, 0x00, 0x00))
            i += 1
            continue
        if ln.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                cells = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                if not all(set(c) <= set("-: ") for c in cells):
                    rows.append(cells)
                i += 1
            if rows:
                ncols = max(len(r) for r in rows)
                t = doc.add_table(rows=len(rows), cols=ncols)
                three_line(t)
                num_cols = ({4} if current_table.startswith("Table 1.")
                            else {1} if current_table.startswith("Table 2.") else set())
                for ri, row in enumerate(rows):
                    for ci in range(ncols):
                        p = t.cell(ri, ci).paragraphs[0]
                        p.paragraph_format.space_after = Pt(1)
                        if ci in num_cols:
                            p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
                        add_rich(p, row[ci] if ci < len(row) else "", size=9, base_bold=(ri == 0))
                n_tbl += 1
            continue
        m = re.match(r"\*\*(Fig \d|S1 Fig)\.", ln)
        if in_legends and m:
            fp = FIGMAP.get(m.group(1))
            if fp and fp.exists():
                p = doc.add_paragraph()
                p.add_run().add_picture(str(fp), width=Inches(6.9))
                n_fig += 1
            p = doc.add_paragraph()
            add_rich(p, ln, size=10)
            i += 1
            continue
        if in_refs:
            p = doc.add_paragraph()
            p.paragraph_format.space_after = Pt(2)
            add_rich(p, ln, size=9.5)
            n_ref += 1
            i += 1
            continue
        p = doc.add_paragraph()
        mt = re.match(r"\*\*(Table \d)\.", ln)
        if mt:
            current_table = mt.group(1) + "."
        if ln.startswith("**Table ") or re.match(r"\*\*S\d (Table|Checklist)", ln):
            p.paragraph_format.space_before = Pt(6)
        is_note = bool(re.match(r"\*\*Table \d+ notes:", ln))
        add_rich(p, ln, size=9.5 if is_note else 11)
        i += 1

    doc.save(str(OUT))
    print("SAVED", OUT, "refs", n_ref, "tables", n_tbl, "figures", n_fig,
          "size_kb", round(OUT.stat().st_size / 1024, 1))


if __name__ == "__main__":
    main()
