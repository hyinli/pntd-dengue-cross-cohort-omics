#!/usr/bin/env python3
"""Apply aa-manuscript-check (SCI requirements 1-32) text fixes to manuscript_draft.md.

Idempotent: safe to re-run after fixes have been applied.
"""
from __future__ import annotations

from pathlib import Path

P = Path(__file__).resolve().parent / "manuscript_draft.md"
s = P.read_text(encoding="utf-8")


def rep(old: str, new: str, expected: int = 1) -> None:
    global s
    c = s.count(old)
    if c == 0 and s.count(new) == expected:
        return  # already applied
    assert c == expected, f"expected {expected} match(es), got {c}: {old[:100]}"
    s = s.replace(old, new)


# 1. Uniform American spelling (clause 12)
for a, b in [
    ("reanalysed", "reanalyzed"),
    ("meta-analysed", "meta-analyzed"),
    ("analysed", "analyzed"),
    ("reanalysing", "reanalyzing"),
    ("analysing", "analyzing"),
    ("behaviour", "behavior"),
    ("neutrophil-centred", "neutrophil-centered"),
    ("median-centred", "median-centered"),
    ("centres", "centers"),
    ("centred", "centered"),
    ("centre", "center"),
    ("haemorrhagic", "hemorrhagic"),
    ("haemorrhage", "hemorrhage"),
    ("leucocytes", "leukocytes"),
    ("Signalling", "Signaling"),
    ("totalling", "totaling"),
    ("labelled", "labeled"),
]:
    s = s.replace(a, b)

# 2. Abstract: spell out CI at first use (clause 4)
rep(
    "The neutrophil score yielded a pooled area under the receiver operating characteristic curve "
    "of 0.700 (95% CI 0.616–0.783) but 0.394 (0.176–0.612) in GSE51808.",
    "The neutrophil score yielded a pooled area under the receiver operating characteristic curve "
    "of 0.700 with a 95% confidence interval (CI) of 0.616–0.783, but 0.394 (0.176–0.612) in GSE51808.",
)

# 3. Results: keep data only, move interpretation/limitations to Discussion (clause 9)
rep(
    "Because GSE51808 contains no day-of-fever or age fields, stratification by sampling day or age "
    "was possible only in GSE43777 and GSE25001, not in GSE51808; within GSE51808 the available "
    "stratification variables were clinical group (18 DF, 10 DHF, 9 healthy controls, "
    "19 convalescent samples).",
    "Day-of-fever and age fields were available in GSE43777 and GSE25001; within GSE51808 the "
    "available stratification variables were clinical group (18 DF, 10 DHF, 9 healthy controls, "
    "19 convalescent samples).",
)
rep(
    " Thus the sub-unity AUC in GSE51808 reflects a reversal of the within-acute severity gradient "
    "rather than a global failure to distinguish acute infection from health.",
    "",
)
rep(
    ", an estimate with only one residual degree of freedom that is too unstable to be interpreted "
    "as absence of heterogeneity.",
    " (k = 2, one residual degree of freedom).",
)
rep(
    " Because each cohort-level covariate is collinear with cohort identity at k = 3, these "
    "proportions are descriptive decomposition rather than causal attribution (S9 Table).",
    " (S9 Table).",
)

# 4. S1 Fig panel citation spacing (clause 4 / 17)
s = s.replace("S1 FigA", "S1 Fig A").replace("S1 FigB", "S1 Fig B")
s = s.replace("S1 FigC", "S1 Fig C").replace("S1 FigD", "S1 Fig D")

# 5. Figure legends: align with revised plotting palette and add statistical annotation (clause 16)
rep(
    "blue-grey, FDR < 0.05 with |log2FC| ≤ 1",
    "medium grey, FDR < 0.05 with |log2FC| ≤ 1",
)
rep(
    "red points are secreted proteins and grey points non-secreted proteins, with selected acute-phase proteins labeled. "
    "(B) Estimates for six representative acute-phase proteins across four analysis sets: all proteins, secreted proteins "
    "only, secreted proteins excluding residual markers, and residual-proxy-adjusted secreted proteins. Points are "
    "horizontally offset within each protein for visibility; LRG1, SERPING1, CFP and CFI remain elevated after "
    "adjustment, whereas CRP and SAA1 attenuate to non-significance. log2FC, log2 fold change.",
    "red points are secreted proteins and medium-grey points non-secreted proteins, with selected acute-phase proteins "
    "labeled. (B) Estimates for six representative acute-phase proteins across four analysis sets: all proteins, "
    "secreted proteins only, secreted proteins excluding residual markers, and residual-proxy-adjusted secreted "
    "proteins. Red and dark blue denote the two emphasized sets and light and medium grey the remaining two; point "
    "shapes and the legend distinguish all four sets. Points are horizontally offset within each protein for "
    "visibility. LRG1, SERPING1, CFP and CFI remain elevated after adjustment, whereas CRP and SAA1 attenuate to "
    "non-significance at Benjamini-Hochberg FDR < 0.05 (q = 0.781 and 0.979, respectively). FDR, false discovery "
    "rate; log2FC, log2 fold change; q, Benjamini-Hochberg-adjusted p value.",
)
rep(
    "(B) Within-cohort z-scored neutrophil module score (mean ± SD)",
    "(B) Within-cohort z-scored neutrophil module score (mean and 95% CI)",
)

# 6. Table column units and self-explanatory table notes (clauses 29③④)
rep(
    "| Layer | Accession | Platform / acquisition | Specimen | Arrays or assays | Independent units | Clinical contrast | Analytic role |",
    "| Layer | Accession | Platform / acquisition | Specimen | Arrays or assays (n) | Independent units (n) | Clinical contrast | Analytic role |",
)
rep(
    "| Gene | Meta log2FC | Direction in severe dengue | Functional annotation |",
    "| Gene | Meta log2FC (log2 units) | Direction in severe dengue | Functional annotation |",
)
rep(
    "| Protein | PXD052720 | Orbitrap Exploris 480, DIA | Serum | 30 | 19 dengue, 11 normal | Case vs control | Primary proteome |\n",
    "| Protein | PXD052720 | Orbitrap Exploris 480, DIA | Serum | 30 | 19 dengue, 11 normal | Case vs control | Primary proteome |\n\n"
    "**Table 1 notes:** n, number of arrays or assays and independent patient-level units, respectively; "
    "DF, dengue fever; DHF, dengue hemorrhagic fever; DSS, dengue shock syndrome; DIA, data-independent "
    "acquisition; GEO, Gene Expression Omnibus; GPL, GEO Platform; PXD, PRIDE Project accession. "
    "Independent units are patient-level counts for the primary meta-analysis cohorts; healthy controls and "
    "convalescent samples in GSE51808 are indexed but excluded from the severe-versus-mild contrast. "
    "Severity labels follow the definitions of the original studies; numeric columns are right-aligned.\n",
)
rep(
    "| SLAMF8 | -0.59 | Down | Signaling lymphocytic activation molecule family 8 |\n",
    "| SLAMF8 | -0.59 | Down | Signaling lymphocytic activation molecule family 8 |\n\n"
    "**Table 2 notes:** log2FC, log2 fold change from the inverse-variance fixed-effect meta-analysis; "
    "FDR, false discovery rate; q, Benjamini-Hochberg-adjusted p value; DF, dengue fever; DHF, dengue "
    "hemorrhagic fever. Positive values indicate higher abundance in severe dengue (Up) and negative "
    "values lower abundance (Down). All listed genes have FDR < 0.05 and |log2FC| > 0.5; effect estimates "
    "are reported to two decimal places and numeric columns are right-aligned.\n",
)

P.write_text(s, encoding="utf-8")
print("APPLIED text fixes to", P.name)
