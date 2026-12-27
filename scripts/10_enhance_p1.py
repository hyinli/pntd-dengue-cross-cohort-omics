#!/usr/bin/env python3
"""P1 enhancement: random-effects meta, leave-one-cohort-out sensitivity,
bootstrap 95% CI, and neutrophil-score discrimination (AUC, calibration, DCA)."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from scipy import stats
from statsmodels.api import Logit

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module
rna_mod = import_module("02_rna")

BASE = Path(__file__).resolve().parent
OUT = BASE / "out"
RNG = np.random.default_rng(20261226)
COHORTS = ["GSE43777_GPL570", "GSE25001", "GSE51808"]
NEUTRO = ["CEACAM8", "MMP8", "LTF", "DEFA4", "CAMP", "MPO", "LCN2", "S100P", "PGLYRP1", "TCN1", "MCEMP1"]
NBOOT = 1000


def rd(name: str) -> list[dict]:
    with (OUT / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def wr(name: str, rows: list[dict]):
    with (OUT / name).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def welch_fc(mat_g: np.ndarray, a: np.ndarray, b: np.ndarray):
    """Per-gene Welch log2FC and SE for a gene x sample matrix."""
    x, y = mat_g[:, a], mat_g[:, b]
    mx, my = np.nanmean(x, axis=1), np.nanmean(y, axis=1)
    vx, vy = np.nanvar(x, axis=1, ddof=1), np.nanvar(y, axis=1, ddof=1)
    se2 = vx / len(a) + vy / len(b)
    return mx - my, np.sqrt(np.maximum(se2, 0.05 ** 2))


def dl_meta(fc: np.ndarray, se: np.ndarray):
    """DerSimonian-Laird random-effects pooling; fc/se shape (genes, k)."""
    se = np.maximum(se, 0.05)  # same SE floor as 02_rna.py fixed-effect meta
    w = 1.0 / se ** 2
    fe = np.sum(w * fc, axis=1) / np.sum(w, axis=1)
    se_fe = 1.0 / np.sqrt(np.sum(w, axis=1))
    k = fc.shape[1]
    Q = np.sum(w * (fc - fe[:, None]) ** 2, axis=1)
    C = np.sum(w, axis=1) - np.sum(w ** 2, axis=1) / np.sum(w, axis=1)
    tau2 = np.maximum(0.0, (Q - (k - 1)) / np.maximum(C, 1e-12))
    wr_ = 1.0 / (se ** 2 + tau2[:, None])
    re = np.sum(wr_ * fc, axis=1) / np.sum(wr_, axis=1)
    se_re = 1.0 / np.sqrt(np.sum(wr_, axis=1))
    i2 = np.maximum(0.0, (Q - (k - 1)) / np.maximum(Q, 1e-12)) * 100.0
    return {"fe": fe, "se_fe": se_fe, "re": re, "se_re": se_re,
            "Q": Q, "tau2": tau2, "I2": i2}


def delong_auc(score: np.ndarray, label: np.ndarray):
    """Exact DeLong AUC and 95% CI (midrank tie handling)."""
    pos, neg = score[label == 1], score[label == 0]
    n1, n0 = len(pos), len(neg)
    pos_count = np.array([np.sum(neg < x) + 0.5 * np.sum(neg == x) for x in pos])
    neg_count = np.array([np.sum(pos > y) + 0.5 * np.sum(pos == y) for y in neg])
    auc = float(pos_count.mean() / n0)
    s1 = np.var(pos_count / n0, ddof=1)
    s2 = np.var(neg_count / n1, ddof=1)
    se = np.sqrt(max(s1 / n1 + s2 / n0, 1e-12))
    lo, hi = np.clip(auc - 1.96 * se, 0, 1), np.clip(auc + 1.96 * se, 0, 1)
    return float(auc), float(se), float(lo), float(hi)


def main():
    samples = rna_mod.rd if hasattr(rna_mod, "rd") else None
    sample_rows = list(csv.DictReader((OUT / "samples.tsv").open(encoding="utf-8"), delimiter="\t"))

    # Load per-cohort DE for meta inputs
    de = rd("rna_cohort_deg.tsv")
    de_by = {(r["cohort"], r["contrast"], r["gene"]): r for r in de}
    cohort_data = {}
    for key in COHORTS:
        ids, mat = rna_mod.load_matrix(key)
        mat = rna_mod.quantile_normalize(mat)
        mat, genes, nprobe = rna_mod.collapse_genes(ids, mat, rna_mod.PLATFORM[key])
        full = [s for s in sample_rows if s["cohort"] == key]
        idx = {s["sample_id"]: i for i, s in enumerate(full)}
        sub = rna_mod.choose_one_per_patient(full)
        sev = [idx[s["sample_id"]] for s in sub if s["severity_class"] == "Severe"]
        mild = [idx[s["sample_id"]] for s in sub if s["severity_class"] == "Mild"]
        gi = {g: i for i, g in enumerate(genes)}
        cohort_data[key] = {
            "genes": genes, "idx": gi, "mat": mat,
            "severe": np.array(sev), "mild": np.array(mild),
            "meta": [de_by[(key, "Severe_vs_Mild", g)] for g in genes
                     if (key, "Severe_vs_Mild", g) in de_by],
        }
        print(f"loaded {key}: genes={len(genes)}, severe={len(sev)}, mild={len(mild)}")

    # ---- 1. Random-effects meta on genes common to all three cohorts ----
    common = set(cohort_data[COHORTS[0]]["genes"])
    for key in COHORTS[1:]:
        common &= set(cohort_data[key]["genes"])
    common = sorted(common)
    fc, se = [], []
    for key in COHORTS:
        d = {r["gene"]: r for r in cohort_data[key]["meta"]}
        fc.append([float(d[g]["log2FC"]) for g in common])
        se.append([float(d[g]["se"]) for g in common])
    fc, se = np.array(fc).T, np.array(se).T
    m = dl_meta(fc, se)
    p_fe = 2 * stats.norm.sf(np.abs(m["fe"] / m["se_fe"]))
    p_re = 2 * stats.norm.sf(np.abs(m["re"] / m["se_re"]))
    q_fe, q_re = rna_mod.bh_fdr(p_fe), rna_mod.bh_fdr(p_re)
    meta_rows = [{
        "gene": g, "k": 3,
        "log2FC_FE": m["fe"][i], "se_FE": m["se_fe"][i], "p_FE": p_fe[i], "q_FE": q_fe[i],
        "ci_FE_low": m["fe"][i] - 1.96 * m["se_fe"][i], "ci_FE_high": m["fe"][i] + 1.96 * m["se_fe"][i],
        "log2FC_RE": m["re"][i], "se_RE": m["se_re"][i], "p_RE": p_re[i], "q_RE": q_re[i],
        "ci_RE_low": m["re"][i] - 1.96 * m["se_re"][i], "ci_RE_high": m["re"][i] + 1.96 * m["se_re"][i],
        "Q": m["Q"][i], "I2_pct": m["I2"][i], "tau2": m["tau2"][i],
    } for i, g in enumerate(common)]
    wr("rna_meta_random.tsv", meta_rows)
    print(f"FE sig {int((q_fe<0.05).sum())}, RE sig {int((q_re<0.05).sum())}")

    # ---- 2. Leave-one-cohort-out sensitivity ----
    prim_sig = {r["gene"] for r in rd("rna_meta_deg.tsv") if float(r["q"]) < 0.05}
    loo = []
    for drop in COHORTS:
        keep = [k for k in COHORTS if k != drop]
        f2, s2 = [], []
        for key in keep:
            d = {r["gene"]: r for r in cohort_data[key]["meta"]}
            f2.append([float(d[g]["log2FC"]) for g in common])
            s2.append([float(d[g]["se"]) for g in common])
        mm = dl_meta(np.array(f2).T, np.array(s2).T)
        pp = 2 * stats.norm.sf(np.abs(mm["fe"] / mm["se_fe"]))
        qq = rna_mod.bh_fdr(pp)
        sig = {g for g, q in zip(common, qq) if q < 0.05}
        loo.append({"dropped": drop, "kept": "+".join(keep),
                    "sig_genes": len(sig), "prim_sig_retained": len(sig & prim_sig),
                    "prim_sig_dir_consistent": sum(
                        1 for g in (sig & prim_sig)
                        if np.sign(mm["fe"][common.index(g)]) ==
                        np.sign(next(r["log2FC_FE"] for r in meta_rows if r["gene"] == g))),
                    "neutro_sig": sum(1 for g in NEUTRO if g in sig)})
        for g in NEUTRO:
            if g in common:
                j = common.index(g)
                loo.append({"dropped": drop, "kept": "+".join(keep), "gene": g,
                            "log2FC": mm["fe"][j],
                            "ci_low": mm["fe"][j] - 1.96 * mm["se_fe"][j],
                            "ci_high": mm["fe"][j] + 1.96 * mm["se_fe"][j], "q": qq[j]})
    wr("loo_sensitivity.tsv", [r for r in loo if "sig_genes" in r])
    wr("loo_neutrophil_genes.tsv", [r for r in loo if "gene" in r])

    # ---- 3. Cohort-stratified patient bootstrap 95% CI (B=1000) on primary significant genes ----
    boot_targets = sorted(prim_sig)
    boot = {g: [] for g in boot_targets}
    boot_re = {g: [] for g in boot_targets}
    for key in COHORTS:
        cd = cohort_data[key]
        cd["boot_gi"] = np.array([cd["idx"][g] for g in boot_targets if g in cd["idx"]])
        cd["boot_genes"] = [g for g in boot_targets if g in cd["idx"]]
    common_boot = sorted(set.intersection(*[set(cd["boot_genes"]) for cd in cohort_data.values()]))
    for b in range(NBOOT):
        f3, s3 = [], []
        for key in COHORTS:
            cd = cohort_data[key]
            a = RNG.choice(cd["severe"], len(cd["severe"]), replace=True)
            c = RNG.choice(cd["mild"], len(cd["mild"]), replace=True)
            sub_mat = cd["mat"][cd["boot_gi"]]
            fb, sb = welch_fc(sub_mat, a, c)
            f3.append([fb[cd["boot_genes"].index(g)] for g in common_boot])
            s3.append([sb[cd["boot_genes"].index(g)] for g in common_boot])
        mm = dl_meta(np.array(f3).T, np.array(s3).T)
        for j, g in enumerate(common_boot):
            boot[g].append(mm["fe"][j])
            boot_re[g].append(mm["re"][j])
    bmap, brmap = ({r["gene"]: r for r in meta_rows}), ({r["gene"]: r for r in rd("rna_meta_deg.tsv")})
    boot_rows = []
    for g in common_boot:
        arr, arr_re = np.array(boot[g]), np.array(boot_re[g])
        boot_rows.append({
            "gene": g, "log2FC_FE": bmap[g]["log2FC_FE"],
            "boot_ci_low": float(np.percentile(arr, 2.5)), "boot_ci_high": float(np.percentile(arr, 97.5)),
            "log2FC_RE": bmap[g]["log2FC_RE"],
            "boot_RE_ci_low": float(np.percentile(arr_re, 2.5)), "boot_RE_ci_high": float(np.percentile(arr_re, 97.5)),
            "q_FE": bmap[g]["q_FE"], "q_RE": bmap[g]["q_RE"],
            "I2_pct": bmap[g]["I2_pct"], "tau2": bmap[g]["tau2"],
            "dir_consistent_frac": float(np.mean(np.sign(arr) == np.sign(bmap[g]["log2FC_FE"]))),
        })
    wr("rna_meta_bootstrap.tsv", boot_rows)

    # ---- 4. Neutrophil module score, discrimination, calibration, decision curve ----
    scores = {}
    for key in COHORTS:
        cd = cohort_data[key]
        sub = np.concatenate([cd["severe"], cd["mild"]])
        y = np.concatenate([np.ones(len(cd["severe"])), np.zeros(len(cd["mild"]))]).astype(int)
        zlist = []
        for g in NEUTRO:
            if g not in cd["idx"]:
                continue
            v = cd["mat"][cd["idx"][g], sub]
            sd = float(np.nanstd(v, ddof=1))
            zlist.append((v - np.nanmean(v)) / sd if sd > 0 else np.zeros_like(v))
        score = np.nanmean(np.array(zlist), axis=0)
        ok = ~np.isnan(score)
        scores[key] = {"score": score[ok], "y": y[ok], "sample_id": [s for s, k in zip(sub, ok) if k]}
        auc, se_a, lo, hi = delong_auc(score[ok], y[ok])
        print(f"AUC {key}: {auc:.3f} ({lo:.3f}-{hi:.3f}), n={ok.sum()}")
        for s_id, sc, yy in zip(scores[key]["sample_id"], score[ok], y[ok]):
            pass

    # pooled score (within-cohort z, so directly comparable)
    pool_s = np.concatenate([scores[k]["score"] for k in COHORTS])
    pool_y = np.concatenate([scores[k]["y"] for k in COHORTS])
    auc_p, se_p, lo_p, hi_p = delong_auc(pool_s, pool_y)
    # stratified bootstrap CI for pooled AUC
    bauc = []
    for _ in range(NBOOT):
        ss, yy = [], []
        for key in COHORTS:
            d = scores[key]
            n1, n0 = int(d["y"].sum()), int((1 - d["y"]).sum())
            p1 = RNG.choice(np.where(d["y"] == 1)[0], n1, replace=True)
            p0 = RNG.choice(np.where(d["y"] == 0)[0], n0, replace=True)
            ss.append(d["score"][np.concatenate([p1, p0])])
            yy.append(d["y"][np.concatenate([p1, p0])])
        bauc.append(delong_auc(np.concatenate(ss), np.concatenate(yy))[0])
    pool_lo, pool_hi = float(np.percentile(bauc, 2.5)), float(np.percentile(bauc, 97.5))

    def roc_points(sc, yy):
        o = np.argsort(-sc)
        ys = yy[o]
        tp = np.cumsum(ys) / ys.sum()
        fp = np.cumsum(1 - ys) / (1 - ys).sum()
        return np.concatenate([[0.0], fp]), np.concatenate([[0.0], tp])

    roc_rows = []
    for key in COHORTS:
        f, t = roc_points(scores[key]["score"], scores[key]["y"])
        roc_rows.extend({"cohort": key, "fpr": a, "tpr": b} for a, b in zip(f, t))
    f, t = roc_points(pool_s, pool_y)
    roc_rows.extend({"cohort": "Pooled", "fpr": a, "tpr": b} for a, b in zip(f, t))
    wr("p1_roc.tsv", roc_rows)

    fit = Logit(pool_y, np.column_stack([np.ones(len(pool_y)), pool_s])).fit(disp=False)
    pred = fit.predict(np.column_stack([np.ones(len(pool_y)), pool_s]))
    qs = np.quantile(pred, np.linspace(0, 1, 6))
    cal = []
    for i in range(5):
        msk = (pred >= qs[i]) & (pred <= qs[i + 1] if i == 4 else pred < qs[i + 1])
        if msk.sum():
            cal.append({"bin": i + 1, "n": int(msk.sum()), "mean_pred": float(pred[msk].mean()),
                        "obs_prop": float(pool_y[msk].mean())})
    hl_stat = sum((c["n"] * (c["obs_prop"] - c["mean_pred"]) ** 2) /
                  max(c["mean_pred"] * (1 - c["mean_pred"]), 1e-9) for c in cal)
    hl_p = float(stats.chi2.sf(hl_stat, max(len(cal) - 2, 1)))

    dca = []
    for t in np.arange(0.05, 0.91, 0.05):
        tp = int(np.sum((pred >= t) & (pool_y == 1)))
        fp = int(np.sum((pred >= t) & (pool_y == 0)))
        N = len(pool_y)
        nb = tp / N - (fp / N) * (t / (1 - t))
        nb_all = (pool_y.mean() / 1.0) - ((1 - pool_y.mean()) * (t / (1 - t)))
        dca.append({"threshold": float(t), "nb_model": nb, "nb_treat_all": nb_all, "nb_treat_none": 0.0})

    discrimin = {
        "cohort_auc": {k: delong_auc(scores[k]["score"], scores[k]["y"]) for k in COHORTS},
        "pooled_auc": [auc_p, se_p, lo_p, hi_p], "pooled_auc_boot_ci": [pool_lo, pool_hi],
        "calibration": cal, "hl_stat": hl_stat, "hl_p": hl_p,
        "logit_intercept": float(fit.params[0]), "logit_slope": float(fit.params[1]),
        "dca": dca, "n_pooled": int(len(pool_y)), "n_severe": int(pool_y.sum()),
        "n_mild": int((1 - pool_y).sum()), "n_boot": NBOOT,
        "fe_sig": int((q_fe < 0.05).sum()), "re_sig": int((q_re < 0.05).sum()),
        "loo": [r for r in loo if "sig_genes" in r],
        "boot_ci_width_median": float(np.median([r["boot_ci_high"] - r["boot_ci_low"] for r in boot_rows])),
        "neutro_boot": [r for r in boot_rows if r["gene"] in NEUTRO],
    }
    (OUT / "p1_enhancement.json").write_text(json.dumps(discrimin, indent=1), encoding="utf-8")
    wr("p1_dca.tsv", dca)
    wr("p1_calibration.tsv", cal)

    lines = ["# P1 增强结果（随机效应＋留一队列＋bootstrap CI＋判别力）", "",
             f"- 固定效应显著 {int((q_fe<0.05).sum())}；DerSimonian-Laird 随机效应显著 {int((q_re<0.05).sum())}；bootstrap {NBOOT} 次，主显著基因 CI 中位宽度 {discrimin['boot_ci_width_median']:.3f} log2 单位",
             f"- 留一队列：主 431 基因保留数 " + ", ".join(
                 f"去 {r['dropped']}={r['prim_sig_retained']}（方向一致 {r['prim_sig_dir_consistent']}）" for r in discrimin["loo"]), ""]
    lines.append("| 队列 | AUC | DeLong 95% CI | n (重症/轻症) |")
    lines.append("|---|---:|---|---:|")
    for k, v in discrimin["cohort_auc"].items():
        lines.append(f"| {k} | {v[0]:.3f} | {v[2]:.3f}–{v[3]:.3f} | {len(scores[k]['y'])} |")
    lines.append(f"| **Pooled** | **{auc_p:.3f}** | **{lo_p:.3f}–{hi_p:.3f}** (分层 bootstrap {pool_lo:.3f}–{pool_hi:.3f}) | {len(pool_y)} ({int(pool_y.sum())}/{int((1-pool_y).sum())}) |")
    lines += ["", f"- 校准：Hosmer-Lemeshow chi2={hl_stat:.2f}, p={hl_p:.3f}；logit 斜率={fit.params[1]:.3f}",
              "", "| 中性粒细胞基因 | FE log2FC | Bootstrap 95% CI | RE q | I² (%) |", "|---|---:|---|---:|---:|"]
    for r in discrimin["neutro_boot"]:
        lines.append(f"| {r['gene']} | {r['log2FC_FE']:+.2f} | {r['boot_ci_low']:+.2f}–{r['boot_ci_high']:+.2f} | {r['q_RE']:.3g} | {r['I2_pct']:.0f} |")
    (OUT / "p1_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
