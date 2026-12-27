#!/usr/bin/env python3
"""S1 Fig: exploratory post hoc diagnostics of cohort dependence.
300 dpi, Times New Roman; expression direction up=red, down=green.
"""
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
plt.rcParams["axes.unicode_minus"] = False
RED, GREEN = "#C62828", "#2E7D32"
BLUE, ORANGE, GREY = "#3C5488", "#E69F00", "#9E9E9E"


def rd(name: str) -> list[dict]:
    with (OUT / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    p01 = json.loads((OUT / "p0p1_enhancement.json").read_text(encoding="utf-8"))
    genes = rd("p0_neutrophil_gene_directions.tsv")
    comp = rd("p0_gse51808_composition.tsv")
    keys = ["GSE43777_GPL570", "GSE25001", "GSE51808"]
    short = {"GSE43777_GPL570": "GSE43777", "GSE25001": "GSE25001", "GSE51808": "GSE51808"}

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.6), dpi=300)
    fig.subplots_adjust(left=0.075, right=0.97, top=0.86, bottom=0.14, wspace=0.30, hspace=0.44)

    # Panel A: per-gene direction across cohorts
    ax = axes[0, 0]
    x = np.arange(len(genes))
    w = 0.26
    for j, k in enumerate(keys):
        vals = np.array([float(r[f"log2FC_{k}"]) for r in genes])
        cols = [RED if v > 0 else GREEN for v in vals]
        ax.bar(x + (j - 1) * w, vals, width=w, color=cols, edgecolor="white", linewidth=0.35,
               alpha=0.95 if j < 2 else 0.80)
    ax.axhline(0, color="black", linewidth=0.7)
    ax.set_xticks(x)
    ax.set_xticklabels([r["gene"] for r in genes], rotation=48, ha="right", fontsize=8.5)
    ax.set_ylabel("log2FC (Severe vs Mild)", fontsize=10)
    ax.set_title("A  Per-gene log2FC (left→right: GSE43777 / GSE25001 / GSE51808)",
                 fontsize=9.8, loc="left", fontweight="bold")
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=RED), plt.Rectangle((0, 0), 1, 1, color=GREEN)],
              labels=["positive (up)", "negative (down)"], fontsize=8.5, frameon=False, loc="upper right")
    ax.set_ylim(-1.2, 1.95)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=8.5)

    # Panel B: score distribution by severity
    ax = axes[0, 1]
    bkeys = keys
    aucs = [p01["p0_gse51808"]["baseline_auc"][k] for k in bkeys]
    ctl = p01["p0_gse51808"]["score_mean_sd"]
    ypos = np.arange(len(bkeys))
    for i, (k, y) in enumerate(zip(bkeys, ypos)):
        s, m = ctl[k]["severe_mean"], ctl[k]["mild_mean"]
        ss, ms = ctl[k]["severe_sd"], ctl[k]["mild_sd"]
        ax.barh(y - 0.17, s, height=0.30, color=BLUE, edgecolor="white", xerr=ss,
                error_kw=dict(ecolor="black", linewidth=0.7, capsize=2))
        ax.barh(y + 0.17, m, height=0.30, color=ORANGE, edgecolor="white", xerr=ms,
                error_kw=dict(ecolor="black", linewidth=0.7, capsize=2))
        ax.text(-1.18, y, f"AUC={aucs[i]:.3f}", va="center", ha="left", fontsize=8, color="black")
    ax.axvline(0, color="black", linewidth=0.7)
    ax.set_yticks(ypos)
    ax.set_yticklabels([short[k] for k in bkeys], fontsize=9)
    ax.invert_yaxis()
    ax.set_xlim(-1.25, 1.80)
    ax.set_xlabel("Neutrophil score (within-cohort z; mean ± SD)", fontsize=10)
    ax.set_title("B  Severe vs Mild score direction", fontsize=11, loc="left", fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=8.5)
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=BLUE), plt.Rectangle((0, 0), 1, 1, color=ORANGE)],
              labels=["Severe (DHF/DSS)", "Mild (DF)"], fontsize=8.5, frameon=False,
              loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2)

    # Panel C: I2 median and RE significant counts (single axis, no twin)
    ax = axes[1, 0]
    i2 = [p01["p1_metaregression"]["neutro_base_I2_median"],
          p01["p1_metaregression"]["neutro_window_I2_median"],
          p01["p1_metaregression"]["neutro_daymatched_I2_median"]]
    nre = [p01["p1_metaregression"]["baseline_re_sig"],
           p01["p1_metaregression"]["window_re_sig"],
           p01["p1_metaregression"]["day_matched_2cohort_re_sig"]]
    labels = [f"Baseline (3 cohorts)\nRE sig n={nre[0]}",
              f"Day 0-6 window (3 cohorts)\nRE sig n={nre[1]}",
              f"Day-matched (2 cohorts)\nRE sig n={nre[2]}"]
    xx = np.arange(3)
    bars = ax.bar(xx, i2, width=0.50, color=[RED, ORANGE, BLUE], edgecolor="white")
    ax.set_xticks(xx)
    ax.set_xticklabels(labels, fontsize=8.5)
    ax.set_ylabel("Median I² of 11 neutrophil genes (%)", fontsize=10)
    ax.set_ylim(0, 112)
    for b, v in zip(bars, i2):
        ax.text(b.get_x() + b.get_width() / 2, v + 2.5, f"{v:.0f}%", ha="center", fontsize=9)
    ax.set_title("C  Sampling-window restriction and I²", fontsize=11, loc="left", fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=8.5)

    # Panel D: GSE51808 composition-sensitivity AUC forest
    ax = axes[1, 1]
    ys = np.arange(len(comp))
    for i, r in enumerate(comp):
        a, lo, hi = float(r["auc"]), float(r["ci_low"]), float(r["ci_high"])
        col = RED if r["comparison"] == "DHF_vs_DF_primary" else BLUE
        ax.plot([lo, hi], [i, i], color=col, linewidth=1.7)
        ax.scatter([a], [i], color=col, s=34, zorder=3)
        ax.text(0.92, i, f"{a:.3f}", va="center", ha="right", fontsize=8, color=col)
    ax.axvline(0.5, color=GREY, linestyle="--", linewidth=1)
    ax.set_yticks(ys)
    ax.set_yticklabels([r["comparison"] for r in comp], fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlim(0.1, 0.95)
    ax.set_xlabel("AUC (95% CI)", fontsize=10)
    ax.set_title("D  GSE51808 composition sensitivity (exploratory)", fontsize=11, loc="left", fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=8.5)

    fig.suptitle("S1 Fig. Exploratory post hoc diagnostics of cohort dependence (hypothesis-generating; not diagnostic validation)",
                 fontsize=11.5, y=0.965)
    out = FIG / "S1_fig_exploratory_cohort_dependence.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("saved", out)


if __name__ == "__main__":
    main()
