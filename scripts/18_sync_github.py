#!/usr/bin/env python3
"""Sync the local GitHub working tree with the revised analysis and submission package."""
from __future__ import annotations

import shutil
from pathlib import Path

BASE = Path(__file__).resolve().parent
SUB = Path(r"E:\2027all\2027paper\yin_paper\投稿整理_PNTD登革热跨队列_20261227")
DEST = Path(r"E:\2027all\2027paper\yin_paper\pntd-dengue-cross-cohort-omics")

FIGURE_SOURCES = [
    "rna_meta_deg.tsv", "prot_deg.tsv", "pathway_enrichment.tsv", "immune_modules.tsv",
    "p1_enhancement.json", "p0p1_enhancement.json", "loo_neutrophil_genes.tsv",
    "prot_sensitivity.tsv", "p1_roc.tsv", "p1_calibration.tsv", "p1_dca.tsv",
    "p0_neutrophil_gene_directions.tsv", "p0_gse51808_composition.tsv",
]
FIGMAP = {
    "fig1_rna_meta_volcano": "Fig1",
    "fig2_prot_volcano": "Fig3",
    "fig3_pathway_cross_omics": "Fig4",
    "fig4_immune_modules": "Fig2",
    "fig5_meta_sensitivity": "Fig5",
    "fig6_discrimination": "Fig6",
    "fig7_proteome_sensitivity": "Fig7",
    "S1_fig_exploratory_cohort_dependence": "S1_Fig",
}


def reset(dirpath: Path):
    if dirpath.exists():
        shutil.rmtree(dirpath)
    dirpath.mkdir(parents=True)


def main():
    for d in ["scripts", "submission", "derived_tables", "figure_source"]:
        reset(DEST / d)
    for p in sorted(BASE.glob("*.py")):
        shutil.copy2(p, DEST / "scripts" / p.name)
    for p in sorted(SUB.iterdir()):
        shutil.copy2(p, DEST / "submission" / p.name)
    for p in sorted((BASE / "out").iterdir()):
        if p.suffix in (".tsv", ".json"):
            shutil.copy2(p, DEST / "derived_tables" / p.name)

    # Self-contained figure source: plotting script + source TSV/JSON + final PNG/PDF in one directory
    fs = DEST / "figure_source"
    shutil.copy2(BASE / "17_revise_figures.py", fs / "17_revise_figures.py")
    for name in FIGURE_SOURCES:
        shutil.copy2(BASE / "out" / name, fs / name)
    for stem, outname in FIGMAP.items():
        for ext in (".png", ".pdf"):
            shutil.copy2(BASE / "out" / "figures" / (stem + ext), fs / (outname + ext))
    (fs / "README.txt").write_text(
        "Self-contained figure reproduction directory. Run 'python 17_revise_figures.py' here "
        "with Python 3.12+, numpy, scipy and matplotlib to regenerate the eight 300 dpi PNG "
        "and vector PDF figures from the source TSV/JSON tables in this directory.\n",
        encoding="ascii",
    )

    (DEST / "README.md").write_text(
        "# Cohort-dependent neutrophil-associated transcriptional severity signal in dengue\n\n"
        "Reproducible analysis package for the PLOS Neglected Tropical Diseases manuscript\n"
        "\"Cohort-dependent neutrophil-associated transcriptional severity signal in dengue with\n"
        "complementary serum secretory proteome evidence\".\n\n"
        "## Data sources (public, de-identified)\n"
        "- GEO: GSE43777 (GPL570, GPL201), GSE25001, GSE51808, GSE38246, GSE25226\n"
        "  (https://www.ncbi.nlm.nih.gov/geo/)\n"
        "- PRIDE: PXD052720 (https://www.ebi.ac.uk/pride/)\n"
        "- Pathway libraries: Enrichr (KEGG_2021_Human, Reactome_2022); protein annotation: UniProt\n\n"
        "## Contents\n"
        "- `scripts/` - end-to-end Python analysis, figure generation and submission packaging (00-18)\n"
        "- `derived_tables/` - sample index, differential expression, meta-analysis, sensitivity "
        "and exploratory post hoc tables (TSV/JSON)\n"
        "- `figure_source/` - plotting script, source tables and final 300 dpi PNG plus vector PDF "
        "figures in one directory for direct reproduction\n"
        "- `submission/` - journal submission files (manuscript, figures in PNG and PDF, cover letter, "
        "STROBE checklist, S1-S9 tables with Notes sheets)\n\n"
        "## Reproduction\n"
        "Run the numbered scripts in `scripts/` in ascending order from the project analysis "
        "directory with Python 3.12+ and packages numpy, scipy, pandas, matplotlib, openpyxl, "
        "xlsxwriter, python-docx, requests. Raw archives are fetched from GEO/PRIDE by `00_fetch.py` "
        "and cached under `data/` (excluded from this repository). `17_revise_figures.py` can also be "
        "run directly inside `figure_source/`.\n\n"
        "## Privacy\n"
        "No account credentials, API tokens, passwords, private email addresses or personal "
        "identifiers are contained in this repository.\n",
        encoding="ascii",
    )
    print("SYNCED", DEST)
    for d in ["", "scripts", "submission", "derived_tables", "figure_source"]:
        print(" ", d or ".", len(list((DEST / d).iterdir())))


if __name__ == "__main__":
    main()
