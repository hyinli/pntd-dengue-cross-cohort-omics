# Cohort-dependent neutrophil-associated transcriptional severity signal in dengue

Reproducible analysis package for the PLOS Neglected Tropical Diseases manuscript
"Cohort-dependent neutrophil-associated transcriptional severity signal in dengue with
complementary serum secretory proteome evidence".

## Data sources (public, de-identified)
- GEO: GSE43777 (GPL570, GPL201), GSE25001, GSE51808, GSE38246, GSE25226
  (https://www.ncbi.nlm.nih.gov/geo/)
- PRIDE: PXD052720 (https://www.ebi.ac.uk/pride/)
- Pathway libraries: Enrichr (KEGG_2021_Human, Reactome_2022); protein annotation: UniProt

## Contents
- `scripts/` - end-to-end Python analysis and figure generation (00-15)
- `derived_tables/` - sample index, differential expression, meta-analysis, sensitivity
  and exploratory post hoc tables (TSV/JSON)
- `submission/figures` files - 300 dpi PNG figures (Fig 1-7 and S1 Fig) are inside `submission/`
- `submission/` - journal submission files (manuscript, figures, cover letter,
  STROBE checklist, S1-S9 tables)

## Reproduction
Run the numbered scripts in `scripts/` in ascending order from the project analysis
directory with Python 3.12+ and packages numpy, scipy, pandas, matplotlib, openpyxl,
python-docx, requests. Raw archives are fetched from GEO/PRIDE by `00_fetch.py`
and cached under `data/` (excluded from this repository).

## Privacy
No account credentials, API tokens, passwords, private email addresses or personal
identifiers are contained in this repository.
