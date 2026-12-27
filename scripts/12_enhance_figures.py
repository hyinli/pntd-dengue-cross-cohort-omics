#!/usr/bin/env python3
"""P1/P2 figures (300 dpi, Times New Roman; up=red, down=green)."""
from __future__ import annotations

import csv
import json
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
RED, GREEN, GREY = "#C62828", "#2E7D32", "#9E9E9E"
NPG = ["#E64B35", "#4DBBD5", "#00A879", "#3C5488", "#F39B7F", "#8491B4"]


def rd(name: str) -> list[dict]:
    with (OUT / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    p1 = json.loads((OUT / "p1_enhancement.json").read_text(encoding="utf-8"))
    p2 = json.loads((OUT / "p2_enhancement.json").read_text(encoding="utf-8"))
    boot = {r["gene"]: r for r in rd("rna_meta_bootstrap.tsv")}
    loo_g = rd("loo_neutrophil_genes.tsv")
    sens = rd("prot_sensitivity.tsv")

    # ---- Fig 5: Forest / sensitivity ----
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 5.4), dpi=300, gridspec_kw={"width_ratios": [1.15, 1]})
    genes = list(p1["neutro_boot"])
    ys = np.arange(len(genes))
    for i, r in enumerate(genes):
        c = RED if r["log2FC_FE"] > 0 else GREEN
        ax1.plot([r["boot_ci_low"], r["boot_ci_high"]], [i, i], color=c, lw=1.6)
        ax1.scatter([r["log2FC_FE"]], [i], s=24, c=c, marker="o", zorder=3, label="Fixed effects" if i == 0 else "")
        ax1.scatter([r["log2FC_RE"]], [i], s=24, marker="D", edgecolors=c, facecolors="none", linewidths=1.2, zorder=4,
                    label="Random effects" if i == 0 else "")
    ax1.axvline(0, color=GREY, lw=0.8, ls="--")
    ax1.set_yticks(ys); ax1.set_yticklabels([r["gene"] for r in genes], fontsize=8.5)
    ax1.set_xlabel("log2FC (Severe / Mild) with bootstrap 95% CI", fontsize=9)
    ax1.set_title("A. Neutrophil-gene meta estimates and 95% CI", fontsize=10)
    ax1.legend(fontsize=7.5, frameon=False, loc="lower right")
    ax1.grid(axis="x", color="#ECEFF1", lw=0.6)

    drops = ["GSE43777_GPL570", "GSE25001", "GSE51808"]
    mat = np.full((len(genes), len(drops)), np.nan)
    qmat = np.full_like(mat, np.nan)
    for r in loo_g:
        if r["dropped"] in drops and r["gene"] in [x["gene"] for x in genes]:
            i = [x["gene"] for x in genes].index(r["gene"])
            j = drops.index(r["dropped"])
            mat[i, j] = float(r["log2FC"])
            qmat[i, j] = float(r["q"])
    vmax = float(np.nanmax(np.abs(mat)))
    im = ax2.imshow(mat, cmap="RdYlGn_r", vmin=-vmax, vmax=vmax, aspect="auto")
    ax2.set_xticks(range(3))
    ax2.set_xticklabels(["drop\nGSE43777", "drop\nGSE25001", "drop\nGSE51808"], fontsize=8)
    ax2.set_yticks(ys); ax2.set_yticklabels([r["gene"] for r in genes], fontsize=8.5)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            star = "*" if qmat[i, j] < 0.05 else ""
            ax2.text(j, i, f"{mat[i,j]:+.2f}{star}", ha="center", va="center", fontsize=6.5,
                     color="black" if abs(mat[i, j]) < 0.75 * vmax else "white")
    ax2.set_title("B. Leave-one-cohort-out log2FC (* q<0.05)", fontsize=10)
    cb = fig.colorbar(im, ax=ax2, fraction=0.046, pad=0.04)
    cb.ax.tick_params(labelsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "fig5_meta_sensitivity.png")
    plt.close(fig)

    # ---- Fig 6: ROC, calibration, decision curve ----
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.2), dpi=300)
    ax = axes[0]
    roc = rd("p1_roc.tsv")
    from collections import defaultdict
    rmap = defaultdict(lambda: ([], []))
    for r in roc:
        rmap[r["cohort"]][0].append(float(r["fpr"]))
        rmap[r["cohort"]][1].append(float(r["tpr"]))
    for j, (k, v) in enumerate(p1["cohort_auc"].items()):
        fpr, tpr = rmap[k]
        ax.plot(fpr, tpr, lw=1.4, color=NPG[j],
                label=f"{k.replace('_GPL570','')}: AUC={v[0]:.3f} ({v[2]:.2f}-{v[3]:.2f})")
    auc_p = p1["pooled_auc"]
    fpr, tpr = rmap["Pooled"]
    ax.plot(fpr, tpr, lw=2.2, color="black",
            label=f"Pooled AUC={auc_p[0]:.3f} ({p1['pooled_auc_boot_ci'][0]:.2f}-{p1['pooled_auc_boot_ci'][1]:.2f})")
    ax.plot([0, 1], [0, 1], color=GREY, lw=0.8, ls="--")
    ax.set_xlabel("1 - Specificity", fontsize=9); ax.set_ylabel("Sensitivity", fontsize=9)
    ax.set_title("A. Discrimination (neutrophil score)", fontsize=10)
    ax.legend(fontsize=6.2, frameon=False, loc="lower right")

    ax = axes[1]
    cal = p1["calibration"]
    ax.plot([0, 1], [0, 1], color=GREY, lw=0.9, ls="--", label="Ideal calibration")
    ax.plot([c["mean_pred"] for c in cal], [c["obs_prop"] for c in cal], "o-",
            color=RED, lw=1.6, ms=5, label=f"Observed (HL p={p1['hl_p']:.2f})")
    ax.set_xlabel("Predicted probability of severe dengue", fontsize=9)
    ax.set_ylabel("Observed proportion", fontsize=9)
    ax.set_title("B. Calibration (5 quantile bins)", fontsize=10)
    ax.legend(fontsize=7, frameon=False, loc="upper left")

    ax = axes[2]
    for r in p1["dca"]:
        pass
    ts = [r["threshold"] for r in p1["dca"]]
    ax.plot(ts, [r["nb_model"] for r in p1["dca"]], lw=2, color=RED, label="Neutrophil score")
    ax.plot(ts, [r["nb_treat_all"] for r in p1["dca"]], lw=1.3, color=NPG[3], ls="--", label="Treat all")
    ax.axhline(0, color=GREY, lw=1, label="Treat none")
    ax.set_xlabel("Threshold probability", fontsize=9); ax.set_ylabel("Net benefit", fontsize=9)
    ax.set_title("C. Decision curve analysis", fontsize=10)
    ax.legend(fontsize=7, frameon=False, loc="upper right")
    fig.tight_layout()
    fig.savefig(FIG / "fig6_discrimination.png")
    plt.close(fig)

    # ---- Fig 7: Proteome sensitivity ----
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.8), dpi=300)
    sec = np.array([r["secreted"] == "yes" for r in sens])
    x = np.array([float(r["log2FC_full"]) for r in sens])
    y = np.array([float(r["log2FC_all_adj"]) for r in sens])
    ax1.scatter(x[~sec], y[~sec], s=6, c="#CFD8DC", alpha=0.55, label="Non-secreted")
    ax1.scatter(x[sec], y[sec], s=7, c=RED, alpha=0.6, label="Secreted")
    core = ["LRG1", "SERPING1", "CRP", "SAA1", "CFP", "CFI"]
    sidx = {r["gene"]: i for i, r in enumerate(sens)}
    for g in core:
        i = sidx[g]
        ax1.scatter([x[i]], [y[i]], s=34, c="#3C5488", edgecolors="black", linewidths=0.5)
        ax1.annotate(g, (x[i], y[i]), fontsize=7.5, xytext=(4, -9), textcoords="offset points", color="#1A237E")
    lim = [-9.5, 7.5]
    ax1.plot(lim, lim, color=GREY, lw=0.9, ls="--")
    ax1.set_xlim(lim); ax1.set_ylim(lim)
    ax1.set_xlabel("Original log2FC (case vs normal)", fontsize=9)
    ax1.set_ylabel("Composition-adjusted log2FC", fontsize=9)
    ax1.set_title("A. Effect attenuation after residual-proxy adjustment", fontsize=10)
    ax1.legend(fontsize=7.5, frameon=False, loc="lower right")

    cols = ["log2FC_full", "log2FC_sec", "log2FC_clean", "log2FC_adj"]
    labels = ["All proteins", "Secreted only", "Secreted,\nno residual", "Residual-\nadjusted"]
    yy = np.arange(len(core))
    for j, (col, lab) in enumerate(zip(cols, labels)):
        vals = []
        for g in core:
            r = sens[sidx[g]]
            v = r[col]
            vals.append(float(v) if v != "" else np.nan)
        off = (j - 1.5) * 0.28
        ax2.scatter(vals, yy + off, s=28, c=NPG[j], label=lab, zorder=3)
    ax2.axvline(0, color=GREY, lw=0.8, ls="--")
    ax2.set_yticks(yy); ax2.set_yticklabels(core, fontsize=9)
    ax2.set_xlabel("log2FC (dengue case / normal control)", fontsize=9)
    ax2.set_title("B. Core acute-phase proteins across sensitivity sets", fontsize=10)
    ax2.legend(fontsize=7.2, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
    fig.tight_layout(rect=[0, 0.09, 1, 1])
    fig.savefig(FIG / "fig7_proteome_sensitivity.png")
    plt.close(fig)
    print("Enhanced figures:", [p.name for p in sorted(FIG.glob("fig[567]*.png"))])


if __name__ == "__main__":
    main()
