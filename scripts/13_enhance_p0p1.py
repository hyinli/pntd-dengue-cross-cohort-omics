#!/usr/bin/env python3
"""Exploratory post hoc analyses of cohort dependence.

P0: GSE51808 stratification and composition-sensitivity diagnostics for the
    11-gene neutrophil score (day/age unavailable in this cohort).
P1: Random-effects metaregression and sampling-window-restricted
    random-effects meta-analysis to decompose I^2, plus leave-one-cohort-out
    random-effects re-testing.

All outputs are explicitly labelled exploratory post hoc / hypothesis-generating.
"""
from __future__ import annotations

import csv
import json
import sys
from importlib import import_module
from pathlib import Path

import numpy as np
from scipy import stats

BASE = Path(__file__).resolve().parent
OUT = BASE / "out"
sys.path.insert(0, str(BASE))
rna = import_module("02_rna")
p1mod = import_module("10_enhance_p1")

COHORTS = ["GSE43777_GPL570", "GSE25001", "GSE51808"]
NEUTRO = p1mod.NEUTRO
RNG = np.random.default_rng(20261227)


def rd(name: str) -> list[dict]:
    with (OUT / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def wr(name: str, rows: list[dict]):
    with (OUT / name).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def dl_meta(fc: np.ndarray, se: np.ndarray):
    """DerSimonian-Laird random-effects pooling, identical SE floor to 10_enhance_p1."""
    return p1mod.dl_meta(fc, se)


def dl_metareg(fc: np.ndarray, se: np.ndarray, x: np.ndarray):
    """Univariate DerSimonian-Laird random-effects metaregression (k studies, p=2).

    fc, se: (g, k); x: (k,) study-level covariate. Method-of-moments tau2.
    Returns beta, se_beta, p_beta, Q_total, Q_res, R2_pct, I2_res_pct, tau2.
    """
    se = np.maximum(se, 0.05)
    k = fc.shape[1]
    X = np.column_stack([np.ones(k), x])  # k x 2
    w = 1.0 / se ** 2                      # g x k
    # Baseline fixed-effect heterogeneity Q (intercept-only, no covariate)
    fe0 = np.sum(w * fc, axis=1) / np.sum(w, axis=1)
    Q_total = np.sum(w * (fc - fe0[:, None]) ** 2, axis=1)
    # Fixed-effect (tau2=0) GLS with covariate
    XtWX = np.einsum("gk,ki,kj->gij", w, X, X)
    XtWy = np.einsum("gk,ki,kg->gi", w, X, fc.T)
    beta_fe = np.linalg.solve(XtWX, XtWy[..., None])[..., 0]
    resid_fe = fc.T - X @ beta_fe.T        # k x g
    P = XtWX
    # Projection matrix for residual quadratic form: W - W X (X' W X)^-1 X' W
    Q_res = np.empty(fc.shape[0])
    for g in range(fc.shape[0]):
        Wg = np.diag(w[g])
        Hg = Wg @ X @ np.linalg.solve(P[g], X.T @ Wg)
        r = resid_fe[:, g]
        Q_res[g] = max(float(r @ (Wg - Hg) @ r), 1e-12)
    # Trace-based C for metaregression: tr(W) - tr((X'WX)^-1 X'W^2X)
    XtW2X = np.einsum("gk,ki,kj->gij", w ** 2, X, X)
    C = np.einsum("gk->g", w) - np.trace(np.linalg.solve(P, XtW2X), axis1=1, axis2=2)
    C = np.einsum("gk->g", w) - np.trace(np.linalg.solve(P, XtW2X), axis1=1, axis2=2)
    tau2 = np.maximum(0.0, (Q_res - (k - 2)) / np.maximum(C, 1e-12))
    wr_ = 1.0 / (se ** 2 + tau2[:, None])
    P_re = np.einsum("gk,ki,kj->gij", wr_, X, X)
    XtWy_re = np.einsum("gk,ki,kg->gi", wr_, X, fc.T)
    beta = np.linalg.solve(P_re, XtWy_re[..., None])[..., 0]
    se_beta = np.sqrt(np.diagonal(np.linalg.inv(P_re), axis1=1, axis2=2))
    resid = fc.T - X @ beta.T
    Q_re = np.einsum("gk,gk->g", wr_, resid.T)
    # Q_re here is the random-effects weighted residual; for I2 use Q_res (RE residual Q
    # at tau2) with df k-p
    I2_res = np.maximum(0.0, (Q_res - (k - 2)) / np.maximum(Q_res, 1e-12)) * 100.0
    R2 = np.maximum(0.0, (Q_total - Q_res) / np.maximum(Q_total, 1e-12)) * 100.0
    p_beta = 2 * stats.norm.sf(np.abs(beta[:, 1] / np.maximum(se_beta[:, 1], 1e-12)))
    return {"beta": beta[:, 1], "se_beta": se_beta[:, 1], "p_beta": p_beta,
            "Q_total": Q_total, "Q_res": Q_res, "R2_pct": R2,
            "I2_res_pct": I2_res, "tau2": tau2}


def mean_sd(vals: np.ndarray):
    v = vals[~np.isnan(vals)]
    return float(np.mean(v)), float(np.std(v, ddof=1))


def main():
    sample_rows = rd("samples.tsv")
    de_rows = rd("rna_cohort_deg.tsv")
    de_by = {(r["cohort"], r["contrast"], r["gene"]): r for r in de_rows}
    meta_re = {r["gene"]: r for r in rd("rna_meta_random.tsv")}

    # Load expression matrices and gene maps
    cdat = {}
    for key in COHORTS:
        ids, mat = rna.load_matrix(key)
        mat = rna.quantile_normalize(mat)
        mat, genes, nprobe = rna.collapse_genes(ids, mat, rna.PLATFORM[key])
        full = [s for s in sample_rows if s["cohort"] == key]
        idx = {s["sample_id"]: i for i, s in enumerate(full)}
        sub = rna.choose_one_per_patient(full)
        sev = np.array([idx[s["sample_id"]] for s in sub if s["severity_class"] == "Severe"])
        mild = np.array([idx[s["sample_id"]] for s in sub if s["severity_class"] == "Mild"])
        cdat[key] = {"genes": genes, "nprobe": nprobe, "gi": {g: i for i, g in enumerate(genes)},
                     "idx": idx, "full": full, "sub": sub, "mat": mat,
                     "severe": sev, "mild": mild}
        print(f"loaded {key}: genes={len(genes)} severe={len(sev)} mild={len(mild)}")

    # Common genes across three cohorts
    common = sorted(set.intersection(*[set(cdat[k]["genes"]) for k in COHORTS]))
    print("common genes:", len(common))
    neutro = [g for g in NEUTRO if g in set(common)]
    print("neutrophil genes in common:", len(neutro), neutro)

    # ==========================================================
    # P0: GSE51808 stratification / composition-sensitivity
    # ==========================================================
    # Score definition identical to 10_enhance_p1.py section 4:
    # within-cohort z-score of each gene over Severe + Mild patient-level samples.
    score_params = {}
    patient_scores = {}
    for key in COHORTS:
        cd = cdat[key]
        sub = np.concatenate([cd["severe"], cd["mild"]])
        y = np.concatenate([np.ones(len(cd["severe"])), np.zeros(len(cd["mild"]))]).astype(int)
        zlist, means, sds = [], {}, {}
        for g in neutro:
            v = cd["mat"][cd["gi"][g], sub].astype(float)
            mu, sd = float(np.nanmean(v)), float(np.nanstd(v, ddof=1))
            means[g], sds[g] = mu, sd
            zlist.append((v - mu) / sd if sd > 0 else np.zeros_like(v))
        score = np.nanmean(np.array(zlist), axis=0)
        ok = ~np.isnan(score)
        patient_scores[key] = {"score": score[ok], "y": y[ok]}
        score_params[key] = {"means": means, "sds": sds}
        auc, se_a, lo, hi = p1mod.delong_auc(score[ok], y[ok])
        sm = float(np.mean(score[ok][y[ok] == 1])); sm_sd = float(np.std(score[ok][y[ok] == 1], ddof=1))
        mm = float(np.mean(score[ok][y[ok] == 0])); mm_sd = float(np.std(score[ok][y[ok] == 0], ddof=1))
        print(f"P0 baseline score {key}: AUC={auc:.3f} severe={sm:.3f}+/-{sm_sd:.3f} mild={mm:.3f}+/-{mm_sd:.3f}")

    # Per-gene cohort log2FC (Severe vs Mild) direction comparison
    p0_gene_rows = []
    for g in neutro:
        row = {"gene": g}
        for key in COHORTS:
            d = de_by.get((key, "Severe_vs_Mild", g))
            row[f"log2FC_{key}"] = float(d["log2FC"]) if d else np.nan
            row[f"q_{key}"] = float(d["q"]) if d else np.nan
        row["direction_consistent_3cohorts"] = int(
            np.sign(row["log2FC_GSE43777_GPL570"]) == np.sign(row["log2FC_GSE25001"]) ==
            np.sign(row["log2FC_GSE51808"]))
        row["direction_consistent_43777_25001"] = int(
            np.sign(row["log2FC_GSE43777_GPL570"]) == np.sign(row["log2FC_GSE25001"]))
        row["sign_51808"] = int(np.sign(row["log2FC_GSE51808"]))
        p0_gene_rows.append(row)
    wr("p0_neutrophil_gene_directions.tsv", p0_gene_rows)
    n_cons = sum(r["direction_consistent_3cohorts"] for r in p0_gene_rows)
    n_cons2 = sum(r["direction_consistent_43777_25001"] for r in p0_gene_rows)
    print(f"P0 direction consistency: 3 cohorts {n_cons}/{len(p0_gene_rows)}, 43777+25001 {n_cons2}/{len(p0_gene_rows)}")

    # GSE51808 composition-sensitivity analyses (all exploratory)
    cd = cdat["GSE51808"]
    idx = cd["idx"]
    par = score_params["GSE51808"]

    def score_group(sample_list):
        zzz = []
        for g in neutro:
            v = cd["mat"][cd["gi"][g], [idx[s["sample_id"]] for s in sample_list]].astype(float)
            zzz.append((v - par["means"][g]) / par["sds"][g])
        sc = np.nanmean(np.array(zzz), axis=0)
        ok = ~np.isnan(sc)
        return sc[ok]

    grp = {g: [s for s in cd["full"] if s["group"] == g] for g in
           ("DF", "DHF", "Healthy", "Convalescent")}
    print("GSE51808 group sizes:", {k: len(v) for k, v in grp.items()})

    comp_specs = [
        ("DHF_vs_DF_primary", grp["DHF"], grp["DF"]),
        ("DHF_DF_vs_Healthy", grp["DHF"] + grp["DF"], grp["Healthy"]),
        ("DF_vs_Healthy", grp["DF"], grp["Healthy"]),
        ("DHF_vs_Healthy", grp["DHF"], grp["Healthy"]),
        ("DHF_vs_DF_Healthy", grp["DHF"], grp["DF"] + grp["Healthy"]),
        ("DHF_vs_Convalescent", grp["DHF"], grp["Convalescent"]),
        ("DF_vs_Convalescent", grp["DF"], grp["Convalescent"]),
    ]
    comp_rows = []
    for label, a, b in comp_specs:
        s1, s0 = score_group(a), score_group(b)
        auc, se_a, lo, hi = p1mod.delong_auc(
            np.concatenate([s1, s0]),
            np.concatenate([np.ones(len(s1)), np.zeros(len(s0))]).astype(int))
        comp_rows.append({
            "comparison": label, "n_num": len(s1), "n_den": len(s0),
            "mean_num_z": float(np.mean(s1)), "mean_den_z": float(np.mean(s0)),
            "auc": auc, "se": se_a, "ci_low": lo, "ci_high": hi,
        })
        print(f"P0 comp {label}: AUC={auc:.3f} ({lo:.3f}-{hi:.3f}), "
              f"mean_num={np.mean(s1):+.3f}, mean_den={np.mean(s0):+.3f}")
    wr("p0_gse51808_composition.tsv", comp_rows)

    # Per-gene AUC within GSE51808 (DHF vs DF)
    s_dhf, s_df = score_group(grp["DHF"]), score_group(grp["DF"])
    gene_auc_rows = []
    for g in neutro:
        v = cd["mat"][cd["gi"][g]]
        a = v[[idx[s["sample_id"]] for s in grp["DHF"]]].astype(float)
        b = v[[idx[s["sample_id"]] for s in grp["DF"]]].astype(float)
        a = a[~np.isnan(a)]
        b = b[~np.isnan(b)]
        auc, _, lo, hi = p1mod.delong_auc(
            np.concatenate([a, b]),
            np.concatenate([np.ones(len(a)), np.zeros(len(b))]).astype(int))
        mu, sd = mean_sd(np.concatenate([a, b]))
        gene_auc_rows.append({"gene": g, "auc_DHF_vs_DF": auc, "ci_low": lo, "ci_high": hi,
                              "mean_DHF": float(np.mean(a)), "mean_DF": float(np.mean(b)),
                              "cohen_d": float((np.mean(a) - np.mean(b)) / max(sd, 1e-9))})
    wr("p0_gse51808_gene_auc.tsv", gene_auc_rows)

    # ==========================================================
    # P1: Window-restricted random-effects meta + metaregression
    # ==========================================================
    # Define comparable acute sampling window: day_num in [0, 6], not Convalescent.
    # GSE51808 has no day field at all -> all 28 acute patients retained and flagged.
    window = {}
    for key in COHORTS:
        cd = cdat[key]
        kept = []
        for s in cd["sub"]:
            if s["phase"] == "Convalescent":
                continue
            dnum = rna.day_num(s["day"])
            if key == "GSE51808":
                kept.append(s)  # day unavailable
            elif dnum <= 6:
                kept.append(s)
        window[key] = kept
        severe = [cd["idx"][s["sample_id"]] for s in kept if s["severity_class"] == "Severe"]
        mild = [cd["idx"][s["sample_id"]] for s in kept if s["severity_class"] == "Mild"]
        window[key] = {"samples": kept, "severe": np.array(severe), "mild": np.array(mild)}
        print(f"P1 window {key}: severe={len(severe)} mild={len(mild)}")

    # Recompute cohort DE within window, same Welch SE definition as 02_rna.de_test
    def window_de(key, genes):
        cd = cdat[key]
        w = window[key]
        a, b = w["severe"], w["mild"]
        x = cd["mat"][[cd["gi"][g] for g in genes], :][:, a].astype(float)
        y = cd["mat"][[cd["gi"][g] for g in genes], :][:, b].astype(float)
        mx, my = np.nanmean(x, axis=1), np.nanmean(y, axis=1)
        vx, vy = np.nanvar(x, axis=1, ddof=1), np.nanvar(y, axis=1, ddof=1)
        se2 = vx / len(a) + vy / len(b)
        return {"log2FC": mx - my, "se": np.sqrt(np.maximum(se2, 0.05 ** 2))}

    wde = {k: window_de(k, common) for k in COHORTS}
    # Baseline from primary DE table (identical to 10_enhance_p1.py)
    base = {}
    for k in COHORTS:
        d = {r["gene"]: r for r in de_rows if r["cohort"] == k and r["contrast"] == "Severe_vs_Mild"}
        base[k] = {"log2FC": np.array([float(d[g]["log2FC"]) for g in common]),
                   "se": np.array([float(d[g]["se"]) for g in common])}

    def meta_from(store, keys):
        fc = np.array([store[k]["log2FC"] for k in keys]).T
        se = np.array([store[k]["se"] for k in keys]).T
        m = dl_meta(fc, se)
        p = 2 * stats.norm.sf(np.abs(m["re"] / np.maximum(m["se_re"], 1e-12)))
        q = rna.bh_fdr(p)
        return m, q

    mb, qb = meta_from(base, COHORTS)
    mw, qw = meta_from(wde, COHORTS)
    mwo, qwo = meta_from(wde, ["GSE43777_GPL570", "GSE25001"])
    prim_sig = {r["gene"] for r in rd("rna_meta_deg.tsv") if float(r["q"]) < 0.05}
    print(f"P1 baseline RE sig={int((qb<0.05).sum())}; window RE sig={int((qw<0.05).sum())}; "
          f"2-cohort day-matched RE sig={int((qwo<0.05).sum())}")

    p1_gene_rows = []
    for i, g in enumerate(common):
        if g not in neutro and g not in prim_sig:
            continue
        p1_gene_rows.append({
            "gene": g, "is_neutro": int(g in neutro), "is_primary_sig": int(g in prim_sig),
            "base_RE_q": qb[i], "base_I2": mb["I2"][i], "base_tau2": mb["tau2"][i],
            "win_RE_q": qw[i], "win_I2": mw["I2"][i], "win_tau2": mw["tau2"][i],
            "win_RE_log2FC": mw["re"][i],
            "win2_RE_q": qwo[i], "win2_I2": mwo["I2"][i], "win2_RE_log2FC": mwo["re"][i],
        })
    wr("p1_metareg_window_genes.tsv", p1_gene_rows)

    # Univariate DL metaregression (k=3, descriptive, covariates collinear with cohort)
    x_dss = np.array([0.0, 1.0, 0.0])  # GSE25001 uses DSS; others DHF
    x_dayknown = np.array([1.0, 0.93, 0.0])  # fraction of acute samples with numeric day
    covars = {"severity_DSS_vs_DHF": x_dss, "day_known_fraction": x_dayknown}
    fc_b = np.array([base[k]["log2FC"] for k in COHORTS]).T
    se_b = np.array([base[k]["se"] for k in COHORTS]).T
    mr_summary = {}
    mr_rows = []
    for cname, xv in covars.items():
        rr = dl_metareg(fc_b, se_b, xv)
        mr_summary[cname] = {
            "median_R2_pct": float(np.median(rr["R2_pct"])),
            "median_I2_res_pct": float(np.median(rr["I2_res_pct"])),
            "median_beta": float(np.median(rr["beta"])),
            "n_beta_p_lt_005": int((rr["p_beta"] < 0.05).sum()),
            "median_tau2": float(np.median(rr["tau2"])),
        }
        for i, g in enumerate(common):
            if g not in neutro and g not in prim_sig:
                continue
            mr_rows.append({"covariate": cname, "gene": g, "is_neutro": int(g in neutro),
                            "beta": rr["beta"][i], "se_beta": rr["se_beta"][i],
                            "p_beta": rr["p_beta"][i], "Q_total": rr["Q_total"][i],
                            "Q_res": rr["Q_res"][i], "R2_pct": rr["R2_pct"][i],
                            "I2_res_pct": rr["I2_res_pct"][i], "tau2": rr["tau2"][i]})
        print(f"P1 metareg {cname}: median R2={mr_summary[cname]['median_R2_pct']:.1f}%, "
              f"median residual I2={mr_summary[cname]['median_I2_res_pct']:.1f}%")
    wr("p1_metareg_covariates.tsv", mr_rows)

    # Leave-one-cohort-out random-effects re-test (11 genes + primary sig count)
    loo_re_rows = []
    loo_re_counts = {}
    for drop in COHORTS:
        keys = [k for k in COHORTS if k != drop]
        mm, qq = meta_from(base, keys)
        loo_re_counts[drop] = int((qq < 0.05).sum())
        for i, g in enumerate(common):
            if g not in neutro:
                continue
            loo_re_rows.append({"dropped": drop, "kept": "+".join(keys), "gene": g,
                                "RE_log2FC": mm["re"][i], "RE_q": qq[i], "I2_pct": mm["I2"][i]})
        print(f"P1 LOO RE drop {drop}: primary sig retained (RE)={loo_re_counts[drop]}")
    wr("p1_loo_random_neutrophil.tsv", loo_re_rows)

    # Aggregate summaries
    nt = set(neutro)
    neutro_base_i2 = [float(meta_re[g]["I2_pct"]) for g in neutro]
    neutro_win_i2 = [mw["I2"][common.index(g)] for g in neutro]
    neutro_win2_i2 = [mwo["I2"][common.index(g)] for g in neutro]
    p0p1 = {
        "exploratory_status": "Exploratory post hoc, hypothesis-generating; not confirmatory",
        "p0_gse51808": {
            "metadata_limit": "No day-of-fever or age fields in GSE51808; stratification by day/age not possible",
            "direction_consistent_3cohorts": n_cons, "direction_consistent_43777_25001": n_cons2,
            "n_neutro": len(neutro),
            "baseline_auc": {k: p1mod.delong_auc(patient_scores[k]["score"], patient_scores[k]["y"])[0]
                             for k in COHORTS},
            "score_mean_sd": {k: {
                "severe_mean": float(np.mean(patient_scores[k]["score"][patient_scores[k]["y"] == 1])),
                "severe_sd": float(np.std(patient_scores[k]["score"][patient_scores[k]["y"] == 1], ddof=1)),
                "mild_mean": float(np.mean(patient_scores[k]["score"][patient_scores[k]["y"] == 0])),
                "mild_sd": float(np.std(patient_scores[k]["score"][patient_scores[k]["y"] == 0], ddof=1)),
            } for k in COHORTS},
            "composition": comp_rows,
            "gene_auc": gene_auc_rows,
        },
        "p1_metaregression": {
            "baseline_re_sig": int((qb < 0.05).sum()),
            "window_re_sig": int((qw < 0.05).sum()),
            "day_matched_2cohort_re_sig": int((qwo < 0.05).sum()),
            "neutro_base_I2_median": float(np.median(neutro_base_i2)),
            "neutro_window_I2_median": float(np.median(neutro_win_i2)),
            "neutro_daymatched_I2_median": float(np.median(neutro_win2_i2)),
            "neutro_base_I2_range": [float(np.min(neutro_base_i2)), float(np.max(neutro_base_i2))],
            "neutro_window_I2_range": [float(np.min(neutro_win_i2)), float(np.max(neutro_win_i2))],
            "covariates": mr_summary,
            "loo_re_primary_sig": loo_re_counts,
            "collinearity_caveat": "With k=3 cohorts, cohort-level covariates are collinear with cohort identity; R2 is descriptive, not causal",
        },
    }
    (OUT / "p0p1_enhancement.json").write_text(json.dumps(p0p1, indent=1), encoding="utf-8")

    lines = ["# P0/P1 探索性事后分析（队列依赖的机制性解释）", "",
             "> 全部结果为探索性事后分析、假设生成性质，不构成诊断性能提升或因果证据。", "",
             "## P0：GSE51808 分层诊断与构成敏感性", "",
             "- 元数据限制：GSE51808 无发热天数与年龄字段，无法按采样天数或年龄分层；可分层维度为疾病严重度分组（DF 18 / DHF 10）与对照构成（Healthy 9 / Convalescent 19）。",
             f"- 11 个中性粒细胞基因 Severe vs Mild log2FC 方向一致性：三队列全部一致 {n_cons}/{len(neutro)}；GSE43777 与 GSE25001 一致 {n_cons2}/{len(neutro)}。",
             "", "| GSE51808 比较（num vs den） | n | AUC | 95% CI | 分值均值 num / den (z) |",
             "|---|---:|---:|---|---:|"]
    for r in comp_rows:
        lines.append(f"| {r['comparison']} | {r['n_num']}/{r['n_den']} | {r['auc']:.3f} | "
                     f"{r['ci_low']:.3f}–{r['ci_high']:.3f} | {r['mean_num_z']:+.3f} / {r['mean_den_z']:+.3f} |")
    lines += ["", "## P1：随机效应元回归与采样窗口分解 I²", "",
              f"- 基线三队列 DL 随机效应显著 {int((qb<0.05).sum())}；限制急性采样窗口（day 0–6，GSE51808 无 day 全保留）后 {int((qw<0.05).sum())}；"
              f"仅保留具备 day 的两队列（GSE43777＋GSE25001）后 {int((qwo<0.05).sum())}。",
              f"- 11 个中性粒细胞基因 I² 中位数：基线 {p0p1['p1_metaregression']['neutro_base_I2_median']:.0f}% → "
              f"限窗 {p0p1['p1_metaregression']['neutro_window_I2_median']:.0f}% → "
              f"两队列 day 匹配 {p0p1['p1_metaregression']['neutro_daymatched_I2_median']:.0f}%。",
              "", "| 单变量元回归协变量（k=3，描述性） | 中位解释异质性 R² (%) | 中位残余 I² (%) |",
              "|---|---:|---:|"]
    for cname, v in mr_summary.items():
        lines.append(f"| {cname} | {v['median_R2_pct']:.1f} | {v['median_I2_res_pct']:.1f} |")
    lines += ["", f"- 留一队列随机效应再检验（431 主显著基因保留数）：" +
              ", ".join(f"去 {k}={v}" for k, v in loo_re_counts.items()), ""]
    (OUT / "p0p1_summary.md").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
