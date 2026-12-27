#!/usr/bin/env python3
"""Final journal-compliant figures (clause 31): <=180 mm double-column width,
300 dpi PNG + vector PDF, Times New Roman, 7-9 pt ticks, 8-10 pt axis/legend labels,
<=2 emphasis colors per panel, 95% CI error bars, consistent red-up/green-down semantics.
"""
from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

BASE = Path(__file__).resolve().parent
OUT = BASE / "out" if (BASE / "out").exists() else BASE
FIG = OUT / "figures" if (OUT / "figures").exists() else OUT
FIG.mkdir(exist_ok=True)

plt.rcParams["font.family"] = "Times New Roman"
plt.rcParams["font.sans-serif"] = ["Times New Roman"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["font.size"] = 9
plt.rcParams["xtick.labelsize"] = 8
plt.rcParams["ytick.labelsize"] = 8
plt.rcParams["axes.labelsize"] = 9
plt.rcParams["legend.fontsize"] = 8

RED, GREEN, GREY = "#C62828", "#2E7D32", "#9E9E9E"
BLUE, ORANGE = "#3C5488", "#E69F00"
LIGHT_GREY, MID_GREY = "#CFD8DC", "#9E9E9E"


def rd(name: str) -> list[dict]:
    with (OUT / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


FIG_NAME_MAP = {
    "fig1_rna_meta_volcano": "Fig1",
    "fig2_prot_volcano": "Fig3",
    "fig3_pathway_cross_omics": "Fig4",
    "fig4_immune_modules": "Fig2",
    "fig5_meta_sensitivity": "Fig5",
    "fig6_discrimination": "Fig6",
    "fig7_proteome_sensitivity": "Fig7",
    "S1_fig_exploratory_cohort_dependence": "S1_Fig",
}


def save_both(fig, name: str):
    if OUT == BASE:  # self-contained figure_source mode: use submission file names
        p = Path(name)
        name = FIG_NAME_MAP.get(p.stem, p.stem) + p.suffix
    png = FIG / name
    fig.savefig(png, dpi=300)
    fig.savefig(png.with_suffix(".pdf"))
    plt.close(fig)
    return png


def volcano(rows, name, title, xlabel, secreted_col=False, fc_thresh=0.5):
    fc = np.array([float(r["log2FC"]) for r in rows])
    q = np.array([float(r["q"]) for r in rows])
    y = -np.log10(np.maximum(q, 1e-300))
    sig = q < 0.05
    up, dn = sig & (fc > fc_thresh), sig & (fc < -fc_thresh)
    mid = sig & ~(up | dn)
    fig, ax = plt.subplots(figsize=(7.0, 5.0), dpi=300)
    if secreted_col:
        ns = np.array([r["secreted"] == "yes" for r in rows])
        ax.scatter(fc[~sig & ns], y[~sig & ns], s=5, c=LIGHT_GREY, alpha=0.5, label="Secreted, NS")
        ax.scatter(fc[~sig & ~ns], y[~sig & ~ns], s=5, c="#ECEFF1", alpha=0.4, label="Non-secreted, NS")
    else:
        ax.scatter(fc[~sig], y[~sig], s=5, c=LIGHT_GREY, alpha=0.5, label="NS")
    ax.scatter(fc[mid], y[mid], s=7, c=MID_GREY, alpha=0.7, label="FDR<0.05, small effect")
    ax.scatter(fc[up], y[up], s=10, c=RED, alpha=0.85, label=f"Up (n={up.sum()})")
    ax.scatter(fc[dn], y[dn], s=10, c=GREEN, alpha=0.85, label=f"Down (n={dn.sum()})")
    ax.axvline(0, color=GREY, lw=0.7, ls="--")
    ax.axhline(-np.log10(0.05), color=GREY, lw=0.7, ls="--")
    ax.set_xlabel(xlabel); ax.set_ylabel("-log10(FDR q)"); ax.set_title(title, fontsize=10)
    ax.legend(frameon=False, loc="upper left")
    fig.tight_layout()
    return save_both(fig, name)


def main():
    rna, prot, enr = rd("rna_meta_deg.tsv"), rd("prot_deg.tsv"), rd("pathway_enrichment.tsv")
    p1 = json.loads((OUT / "p1_enhancement.json").read_text(encoding="utf-8"))
    p01 = json.loads((OUT / "p0p1_enhancement.json").read_text(encoding="utf-8"))
    loo_g, sens = rd("loo_neutrophil_genes.tsv"), rd("prot_sensitivity.tsv")

    # Fig 1 (manuscript): RNA meta volcano
    volcano(rna, "fig1_rna_meta_volcano.png",
            "Dengue severe vs mild: transcriptome meta-analysis",
            "Meta log2FC (Severe / Mild)", fc_thresh=0.5)

    # Fig 2: immune-cell marker modules (English source table)
    mods = [(r["module"], float(r["median_log2FC"])) for r in rd("immune_modules.tsv")]
    if mods:
        fig, ax = plt.subplots(figsize=(6.4, 3.8), dpi=300)
        ax.barh([m[0] for m in mods], [m[1] for m in mods],
                color=[RED if m[1] > 0 else GREEN for m in mods], alpha=0.85)
        ax.axvline(0, color=GREY, lw=0.8)
        ax.set_xlabel("Median log2FC (Severe vs Mild, RNA meta)")
        ax.set_title("Immune-cell marker modules", fontsize=10)
        ax.invert_yaxis(); fig.tight_layout()
        save_both(fig, "fig4_immune_modules.png")

    # Fig 3: serum proteome volcano
    volcano(prot, "fig2_prot_volcano.png",
            "PXD052720 serum proteome: dengue case vs normal control",
            "log2FC (Case / Normal)", secreted_col=True, fc_thresh=1.0)

    # Fig 4: pathway cross-omics scatter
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
    fig.tight_layout()
    save_both(fig, "fig3_pathway_cross_omics.png")

    # Fig 5: random-effects CI forest + leave-one-cohort heatmap
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 3.5), dpi=300,
                                   gridspec_kw={"width_ratios": [1.2, 1]})
    genes = list(p1["neutro_boot"])
    ys = np.arange(len(genes))
    for i, r in enumerate(genes):
        c = RED if r["log2FC_FE"] > 0 else GREEN
        ax1.plot([r["boot_ci_low"], r["boot_ci_high"]], [i, i], color=c, lw=1.6)
        ax1.scatter([r["log2FC_FE"]], [i], s=22, c=c, marker="o", zorder=3,
                    label="Fixed effects" if i == 0 else "")
        ax1.scatter([r["log2FC_RE"]], [i], s=22, marker="D", edgecolors=c,
                    facecolors="none", linewidths=1.1, zorder=4,
                    label="Random effects" if i == 0 else "")
    ax1.axvline(0, color=GREY, lw=0.8, ls="--")
    ax1.set_yticks(ys); ax1.set_yticklabels([r["gene"] for r in genes], fontsize=8)
    ax1.set_xlabel("log2FC (Severe / Mild) with bootstrap 95% CI")
    ax1.set_title("A. Neutrophil-gene meta estimates and 95% CI", fontsize=9.5, loc="left", fontweight="bold")
    ax1.legend(frameon=False, loc="lower right")
    ax1.grid(axis="x", color="#ECEFF1", lw=0.6)

    drops = ["GSE43777_GPL570", "GSE25001", "GSE51808"]
    gnames = [x["gene"] for x in genes]
    mat = np.full((len(genes), len(drops)), np.nan)
    qmat = np.full_like(mat, np.nan)
    for r in loo_g:
        if r["dropped"] in drops and r["gene"] in gnames:
            mat[gnames.index(r["gene"]), drops.index(r["dropped"])] = float(r["log2FC"])
            qmat[gnames.index(r["gene"]), drops.index(r["dropped"])] = float(r["q"])
    vmax = float(np.nanmax(np.abs(mat)))
    im = ax2.imshow(mat, cmap="RdYlGn_r", vmin=-vmax, vmax=vmax, aspect="auto")
    ax2.set_xticks(range(3))
    ax2.set_xticklabels(["drop\nGSE43777", "drop\nGSE25001", "drop\nGSE51808"], fontsize=7.5)
    ax2.set_yticks(ys); ax2.set_yticklabels([r["gene"] for r in genes], fontsize=8)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            star = "*" if qmat[i, j] < 0.05 else ""
            ax2.text(j, i, f"{mat[i,j]:+.2f}{star}", ha="center", va="center", fontsize=7,
                     color="black" if abs(mat[i, j]) < 0.75 * vmax else "white")
    ax2.set_title("B. Leave-one-cohort-out log2FC (* q<0.05)", fontsize=9.5, loc="left", fontweight="bold")
    cb = fig.colorbar(im, ax=ax2, fraction=0.046, pad=0.04)
    cb.ax.tick_params(labelsize=7)
    fig.tight_layout()
    save_both(fig, "fig5_meta_sensitivity.png")

    # Fig 6: ROC, calibration, decision curve (2-row layout, <=2 emphasis colors/panel)
    fig = plt.figure(figsize=(7.0, 5.6), dpi=300)
    gs = fig.add_gridspec(2, 2, hspace=0.46, wspace=0.32)
    ax = fig.add_subplot(gs[0, :])
    roc = rd("p1_roc.tsv")
    rmap = defaultdict(lambda: ([], []))
    for r in roc:
        rmap[r["cohort"]][0].append(float(r["fpr"]))
        rmap[r["cohort"]][1].append(float(r["tpr"]))
    styles = [
        ("GSE43777_GPL570", RED, "-"),
        ("GSE25001", BLUE, "-"),
        ("GSE51808", GREY, "--"),
    ]
    for k, col, ls in styles:
        v = p1["cohort_auc"][k]
        fpr, tpr = rmap[k]
        ax.plot(fpr, tpr, lw=1.4, color=col, ls=ls,
                label=f"{k.replace('_GPL570','')}: AUC={v[0]:.3f} ({v[2]:.2f}-{v[3]:.2f})")
    auc_p = p1["pooled_auc"]
    fpr, tpr = rmap["Pooled"]
    ax.plot(fpr, tpr, lw=2.0, color="black",
            label=f"Pooled AUC={auc_p[0]:.3f} ({p1['pooled_auc_boot_ci'][0]:.2f}-{p1['pooled_auc_boot_ci'][1]:.2f})")
    ax.plot([0, 1], [0, 1], color=GREY, lw=0.8, ls=":")
    ax.set_xlabel("1 - Specificity"); ax.set_ylabel("Sensitivity")
    ax.set_title("A. Discrimination (neutrophil score)", fontsize=9.5, loc="left", fontweight="bold")
    ax.legend(frameon=True, facecolor="white", framealpha=0.85, edgecolor="none", loc="lower right")

    ax = fig.add_subplot(gs[1, 0])
    cal = p1["calibration"]
    ax.plot([0, 1], [0, 1], color=GREY, lw=0.9, ls="--", label="Ideal calibration")
    ax.plot([c["mean_pred"] for c in cal], [c["obs_prop"] for c in cal], "o-",
            color=RED, lw=1.6, ms=5, label=f"Observed (HL p={p1['hl_p']:.2f})")
    ax.set_xlabel("Predicted probability of severe dengue")
    ax.set_ylabel("Observed proportion")
    ax.set_title("B. Calibration (5 quantile bins)", fontsize=9.5, loc="left", fontweight="bold")
    ax.legend(frameon=False, loc="upper left")

    ax = fig.add_subplot(gs[1, 1])
    ts = [r["threshold"] for r in p1["dca"]]
    ax.plot(ts, [r["nb_model"] for r in p1["dca"]], lw=2, color=RED, label="Neutrophil score")
    ax.plot(ts, [r["nb_treat_all"] for r in p1["dca"]], lw=1.3, color=BLUE, ls="--", label="Treat all")
    ax.axhline(0, color=GREY, lw=1, label="Treat none")
    ax.set_xlabel("Threshold probability"); ax.set_ylabel("Net benefit")
    ax.set_title("C. Decision curve analysis", fontsize=9.5, loc="left", fontweight="bold")
    ax.legend(frameon=True, facecolor="white", framealpha=0.85, edgecolor="none", loc="upper right")
    save_both(fig, "fig6_discrimination.png")

    # Fig 7: proteome sensitivity (2 emphasis colors + neutral greys, distinct markers)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 4.8), dpi=300,
                                   gridspec_kw={"width_ratios": [1.05, 1]})
    sec = np.array([r["secreted"] == "yes" for r in sens])
    x = np.array([float(r["log2FC_full"]) for r in sens])
    y = np.array([float(r["log2FC_all_adj"]) for r in sens])
    ax1.scatter(x[~sec], y[~sec], s=6, c=LIGHT_GREY, alpha=0.55, label="Non-secreted")
    ax1.scatter(x[sec], y[sec], s=7, c=RED, alpha=0.6, label="Secreted")
    core = ["LRG1", "SERPING1", "CRP", "SAA1", "CFP", "CFI"]
    sidx = {r["gene"]: i for i, r in enumerate(sens)}
    for g in core:
        i = sidx[g]
        ax1.scatter([x[i]], [y[i]], s=30, c=BLUE, marker="D", edgecolors="black", linewidths=0.5)
        ax1.annotate(g, (x[i], y[i]), fontsize=7, xytext=(4, -9), textcoords="offset points", color="#1A237E")
    lim = [-9.5, 7.5]
    ax1.plot(lim, lim, color=GREY, lw=0.9, ls="--")
    ax1.set_xlim(lim); ax1.set_ylim(lim)
    ax1.set_xlabel("Original log2FC (case vs normal)")
    ax1.set_ylabel("Composition-adjusted log2FC")
    ax1.set_title("A. Effect attenuation after residual-proxy adjustment", fontsize=9.5, loc="left", fontweight="bold")
    ax1.legend(frameon=False, loc="lower right")

    cols = ["log2FC_full", "log2FC_sec", "log2FC_clean", "log2FC_adj"]
    labels = ["All proteins", "Secreted only", "Secreted,\nno residual", "Residual-\nadjusted"]
    markers = ["o", "s", "^", "D"]
    cset = [RED, "#CFD8DC", "#9E9E9E", BLUE]
    yy = np.arange(len(core))
    for j, (col, lab) in enumerate(zip(cols, labels)):
        vals = []
        for g in core:
            v = sens[sidx[g]][col]
            vals.append(float(v) if v != "" else np.nan)
        off = (j - 1.5) * 0.28
        ax2.scatter(vals, yy + off, s=26, c=cset[j], marker=markers[j],
                    edgecolors="black", linewidths=0.35, label=lab, zorder=3)
    ax2.axvline(0, color=GREY, lw=0.8, ls="--")
    ax2.set_yticks(yy); ax2.set_yticklabels(core, fontsize=8.5)
    ax2.set_xlabel("log2FC (dengue case / normal control)")
    ax2.set_title("B. Core proteins across sensitivity sets", fontsize=9, loc="left", fontweight="bold")
    ax2.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2)
    fig.subplots_adjust(left=0.08, right=0.97, top=0.88, bottom=0.30, wspace=0.34)
    save_both(fig, "fig7_proteome_sensitivity.png")

    # S1 Fig: exploratory post hoc diagnostics (double-column width, 95% CI)
    genes_p0 = rd("p0_neutrophil_gene_directions.tsv")
    comp = rd("p0_gse51808_composition.tsv")
    keys = ["GSE43777_GPL570", "GSE25001", "GSE51808"]
    short = {"GSE43777_GPL570": "GSE43777", "GSE25001": "GSE25001", "GSE51808": "GSE51808"}
    n_sev = {"GSE43777_GPL570": 13, "GSE25001": 32, "GSE51808": 10}
    n_mild = {"GSE43777_GPL570": 27, "GSE25001": 80, "GSE51808": 18}

    fig, axes = plt.subplots(2, 2, figsize=(7.0, 6.4), dpi=300)
    fig.subplots_adjust(left=0.09, right=0.97, top=0.90, bottom=0.08, wspace=0.44, hspace=0.72)
    ax = axes[0, 0]
    gx = np.arange(len(genes_p0))
    w = 0.26
    for j, k in enumerate(keys):
        vals = np.array([float(r[f"log2FC_{k}"]) for r in genes_p0])
        cols = [RED if v > 0 else GREEN for v in vals]
        ax.bar(gx + (j - 1) * w, vals, width=w, color=cols, edgecolor="white", linewidth=0.35,
               alpha=0.95 if j < 2 else 0.80)
    ax.axhline(0, color="black", linewidth=0.7)
    ax.set_xticks(gx)
    ax.set_xticklabels([r["gene"] for r in genes_p0], rotation=48, ha="right", fontsize=7.5)
    ax.set_ylabel("log2FC (Severe vs Mild)")
    ax.set_title("A. Per-gene log2FC across three cohorts",
                 fontsize=9, loc="left", fontweight="bold")
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=RED), plt.Rectangle((0, 0), 1, 1, color=GREEN)],
              labels=["positive (up)", "negative (down)"], frameon=False, loc="upper right", fontsize=7.5)
    ax.set_ylim(-1.2, 1.95)
    ax.spines[["top", "right"]].set_visible(False)

    ax = axes[0, 1]
    aucs = [p01["p0_gse51808"]["baseline_auc"][k] for k in keys]
    ctl = p01["p0_gse51808"]["score_mean_sd"]
    ypos = np.arange(len(keys))
    for i, (k, y) in enumerate(zip(keys, ypos)):
        s, m = ctl[k]["severe_mean"], ctl[k]["mild_mean"]
        ss, ms = ctl[k]["severe_sd"], ctl[k]["mild_sd"]
        ci_s = stats.t.ppf(0.975, n_sev[k] - 1) * ss / np.sqrt(n_sev[k])
        ci_m = stats.t.ppf(0.975, n_mild[k] - 1) * ms / np.sqrt(n_mild[k])
        ax.barh(y - 0.17, s, height=0.30, color=BLUE, edgecolor="white", xerr=ci_s,
                error_kw=dict(ecolor="black", linewidth=0.7, capsize=2))
        ax.barh(y + 0.17, m, height=0.30, color=ORANGE, edgecolor="white", xerr=ci_m,
                error_kw=dict(ecolor="black", linewidth=0.7, capsize=2))
        ax.text(-1.18, y, f"AUC={aucs[i]:.3f}", va="center", ha="left", fontsize=7.5, color="black")
    ax.axvline(0, color="black", linewidth=0.7)
    ax.set_yticks(ypos); ax.set_yticklabels([short[k] for k in keys], fontsize=8)
    ax.invert_yaxis(); ax.set_xlim(-1.25, 1.80)
    ax.set_xlabel("Neutrophil score (within-cohort z; mean and 95% CI)", fontsize=8)
    ax.set_title("B. Severe vs Mild score direction", fontsize=9, loc="left", fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=BLUE), plt.Rectangle((0, 0), 1, 1, color=ORANGE)],
              labels=["Severe (DHF/DSS)", "Mild (DF)"], frameon=False,
              loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2, fontsize=7.5)

    ax = axes[1, 0]
    i2 = [p01["p1_metaregression"]["neutro_base_I2_median"],
          p01["p1_metaregression"]["neutro_window_I2_median"],
          p01["p1_metaregression"]["neutro_daymatched_I2_median"]]
    nre = [p01["p1_metaregression"]["baseline_re_sig"],
           p01["p1_metaregression"]["window_re_sig"],
           p01["p1_metaregression"]["day_matched_2cohort_re_sig"]]
    labels = [f"Baseline\n(3 cohorts)\nRE sig n={nre[0]}",
              f"Day 0-6\n(3 cohorts)\nRE sig n={nre[1]}",
              f"Day-matched\n(2 cohorts)\nRE sig n={nre[2]}"]
    xx = np.arange(3)
    bars = ax.bar(xx, i2, width=0.50, color=[RED, BLUE, GREY], edgecolor="white")
    ax.set_xticks(xx); ax.set_xticklabels(labels, fontsize=7)
    ax.set_ylabel("Median I² of 11 neutrophil genes (%)")
    ax.set_ylim(0, 115)
    for b, v in zip(bars, i2):
        ax.text(b.get_x() + b.get_width() / 2, v + 2.5, f"{v:.0f}%", ha="center", fontsize=7.5)
    ax.set_title("C. Sampling-window restriction and I²", fontsize=9, loc="left", fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)

    ax = axes[1, 1]
    ys = np.arange(len(comp))
    for i, r in enumerate(comp):
        a, lo, hi = float(r["auc"]), float(r["ci_low"]), float(r["ci_high"])
        col = RED if r["comparison"] == "DHF_vs_DF_primary" else BLUE
        ax.plot([lo, hi], [i, i], color=col, linewidth=1.7)
        ax.scatter([a], [i], color=col, s=32, zorder=3)
        ax.text(1.02, i, f"{a:.3f}", va="center", ha="right", fontsize=7.5, color=col)
    ax.axvline(0.5, color=GREY, linestyle="--", linewidth=1)
    ax.set_yticks(ys); ax.set_yticklabels([r["comparison"] for r in comp], fontsize=7.5)
    ax.invert_yaxis(); ax.set_xlim(0.1, 1.05)
    ax.set_xlabel("AUC (95% CI)")
    ax.set_title("D. GSE51808 composition sensitivity", fontsize=8.5, loc="left", fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("S1 Fig. Exploratory post hoc diagnostics of cohort dependence (hypothesis-generating; not diagnostic validation)",
                 fontsize=10, y=0.965)
    save_both(fig, "S1_fig_exploratory_cohort_dependence.png")
    print("REVISED FIGURES:", len(list(FIG.glob("*.png"))), "PNG +", len(list(FIG.glob("*.pdf"))), "PDF")


if __name__ == "__main__":
    main()
