#!/usr/bin/env python3
"""Reporting layer: 300-dpi figures (up=red, down=green)."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE = Path(__file__).resolve().parent
OUT = BASE / "out"
FIG = OUT / "figures"
FIG.mkdir(exist_ok=True)
plt.rcParams["font.family"] = "Times New Roman"
plt.rcParams["font.sans-serif"] = ["Times New Roman"]
plt.rcParams["font.size"] = 9
plt.rcParams["xtick.labelsize"] = 8
plt.rcParams["ytick.labelsize"] = 8
plt.rcParams["axes.labelsize"] = 9
plt.rcParams["legend.fontsize"] = 8
RED, GREEN, GREY = "#C62828", "#2E7D32", "#9E9E9E"


def save_both(fig, png):
    fig.savefig(png, dpi=300)
    fig.savefig(png.with_suffix(".pdf"))


def rd(name: str) -> list[dict]:
    with (OUT / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def volcano(rows, path, title, xlabel, secreted_col=False, fc_thresh=0.5):
    fc = np.array([float(r["log2FC"]) for r in rows])
    q = np.array([float(r["q"]) for r in rows])
    y = -np.log10(np.maximum(q, 1e-300))
    sig = q < 0.05
    up, dn = sig & (fc > fc_thresh), sig & (fc < -fc_thresh)
    mid = sig & ~(up | dn)
    fig, ax = plt.subplots(figsize=(7.0, 5.0), dpi=300)
    if secreted_col:
        ns = np.array([r["secreted"] == "yes" for r in rows])
        ax.scatter(fc[~sig & ns], y[~sig & ns], s=5, c="#CFD8DC", alpha=0.5, label="Secreted, NS")
        ax.scatter(fc[~sig & ~ns], y[~sig & ~ns], s=5, c="#ECEFF1", alpha=0.4, label="Non-secreted, NS")
    else:
        ax.scatter(fc[~sig], y[~sig], s=5, c="#CFD8DC", alpha=0.5, label="NS")
    ax.scatter(fc[mid], y[mid], s=7, c="#90A4AE", alpha=0.7, label="FDR<0.05, small effect")
    ax.scatter(fc[up], y[up], s=10, c=RED, alpha=0.85, label=f"Up (n={up.sum()})")
    ax.scatter(fc[dn], y[dn], s=10, c=GREEN, alpha=0.85, label=f"Down (n={dn.sum()})")
    ax.axvline(0, color=GREY, lw=0.7, ls="--")
    ax.axhline(-np.log10(0.05), color=GREY, lw=0.7, ls="--")
    ax.set_xlabel(xlabel); ax.set_ylabel("-log10(FDR q)"); ax.set_title(title, fontsize=10)
    ax.legend(loc="upper left", frameon=False)
    ax.tick_params(labelsize=8)
    fig.tight_layout(); save_both(fig, path); plt.close(fig)


def main():
    rna, prot, enr = rd("rna_meta_deg.tsv"), rd("prot_deg.tsv"), rd("pathway_enrichment.tsv")
    volcano(rna, FIG / "fig1_rna_meta_volcano.png",
            "Dengue severe vs mild: transcriptome meta-analysis", "Meta log2FC (Severe / Mild)", fc_thresh=0.5)
    volcano(prot, FIG / "fig2_prot_volcano.png",
            "PXD052720 serum proteome: dengue case vs normal control", "log2FC (Case / Normal)",
            secreted_col=True, fc_thresh=1.0)

    rx = -np.log10(np.maximum([float(r["rna_p"]) for r in enr], 1e-300))
    py = -np.log10(np.maximum([float(r["prot_p"]) for r in enr], 1e-300))
    fig, ax = plt.subplots(figsize=(6.6, 5.0), dpi=300)
    ax.scatter(rx, py, s=14, c="#B0BEC5", alpha=0.7, label="KEGG pathways (n=%d)" % len(enr))
    for r in [z for z in enr if z["layer"] != "Neither"]:
        x, y = -np.log10(max(float(r["rna_p"]), 1e-300)), -np.log10(max(float(r["prot_p"]), 1e-300))
        c = RED if r["layer"] in ("Concordant", "Protein-only") else GREEN
        ax.scatter([x], [y], s=34, c=c, edgecolors="black", linewidths=0.4)
        ax.annotate(r["pathway"].replace(" signaling pathway", "").replace(" pathway", ""),
                    (x, y), fontsize=7, xytext=(4, 3), textcoords="offset points")
    ax.axhline(-np.log10(0.05), color=GREY, lw=0.7, ls="--")
    ax.axvline(-np.log10(0.05), color=GREY, lw=0.7, ls="--")
    ax.set_xlabel("Transcriptome -log10(p), Severe vs Mild")
    ax.set_ylabel("Secreted proteome -log10(p), Case vs Normal")
    ax.set_title("Pathway-level cross-omics signal (nominal p; none survive BH FDR)", fontsize=10)
    ax.legend(frameon=False)
    fig.tight_layout(); save_both(fig, FIG / "fig3_pathway_cross_omics.png"); plt.close(fig)

    lines = (OUT / "discordance_summary.md").read_text(encoding="utf-8")
    mods, in_tbl = [], False
    for ln in lines.splitlines():
        if ln.startswith("| 模块 |"):
            in_tbl = True; continue
        if in_tbl:
            if not ln.startswith("|"): break
            p = [x.strip() for x in ln.strip("|").split("|")]
            if len(p) == 4 and "---" not in p[2]:
                mods.append((p[0], float(p[2])))
    if mods:
        fig, ax = plt.subplots(figsize=(6.4, 3.8), dpi=300)
        ax.barh([m[0] for m in mods], [m[1] for m in mods],
                color=[RED if m[1] > 0 else GREEN for m in mods], alpha=0.85)
        ax.axvline(0, color=GREY, lw=0.8)
        ax.set_xlabel("Median log2FC (Severe vs Mild, RNA meta)")
        ax.set_title("Immune-cell marker modules", fontsize=10)
        ax.invert_yaxis(); fig.tight_layout()
        save_both(fig, FIG / "fig4_immune_modules.png"); plt.close(fig)
    print("Figures:", ", ".join(p.name for p in sorted(FIG.glob("*.png"))))


if __name__ == "__main__":
    main()
