#!/usr/bin/env python3
"""P2 enhancement: secretory-restricted and composition-adjusted sensitivity of the
serum proteome (PXD052720), using platelet/leukocyte/erythrocyte residual proxies."""
from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

BASE = Path(__file__).resolve().parent
OUT = BASE / "out"
QUANT = BASE.parent / "quant"
DATA = BASE / "data"

PLATELET = ["PF4", "PPBP", "ITGA2B", "GP9", "TUBB1", "GP1BA", "GP1BB", "SELP", "THBS1", "TREML1"]
LEUKOCYTE = ["CEACAM8", "MMP8", "LTF", "DEFA4", "MPO", "LCN2", "S100P", "PGLYRP1", "CAMP",
             "MCEMP1", "S100A8", "S100A9", "CD14", "FCGR3A", "CSF3R", "LYZ", "S100A12"]
ERYTHROCYTE = ["HBA1", "HBA2", "HBB", "HBD", "HBM", "HBQ1", "ALAS2", "AHSP"]
RESIDUAL = sorted(set(PLATELET) | set(LEUKOCYTE) | set(ERYTHROCYTE))


def bh_fdr(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    n = p.size
    order = np.argsort(p)
    q = np.empty(n, float)
    ranked = np.minimum.accumulate((p[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    q[order] = np.clip(ranked, 0, 1)
    return q


def rd(name: str) -> list[dict]:
    with (OUT / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def wr(name: str, rows: list[dict]):
    with (OUT / name).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def welch(mat: np.ndarray, case: np.ndarray, ctrl: np.ndarray):
    x, y = mat[:, case], mat[:, ctrl]
    mx, my = np.nanmean(x, axis=1), np.nanmean(y, axis=1)
    vx, vy = np.nanvar(x, axis=1, ddof=1), np.nanvar(y, axis=1, ddof=1)
    nx, ny = len(case), len(ctrl)
    se2 = vx / nx + vy / ny
    t = np.divide(mx - my, np.sqrt(se2), out=np.zeros_like(mx), where=se2 > 0)
    df = np.divide(se2 ** 2, (vx / nx) ** 2 / max(nx - 1, 1) + (vy / ny) ** 2 / max(ny - 1, 1),
                   out=np.full_like(mx, nx + ny - 2), where=se2 > 0)
    p = 2 * stats.t.sf(np.abs(t), df)
    return mx - my, np.sqrt(np.maximum(se2, 1e-12)), p


def ols_group(mat: np.ndarray, X: np.ndarray):
    """Vectorized multiple regression: matrix (genes, n) ~ X (n, p); returns group coef, se, p."""
    n, k = X.shape
    XtX_inv = np.linalg.pinv(X.T @ X)
    B = (mat @ X) @ XtX_inv.T           # (genes, k)
    resid = mat - B @ X.T
    s2 = np.sum(resid ** 2, axis=1) / (n - k)
    se = np.sqrt(np.maximum(s2 * XtX_inv[1, 1], 1e-12))
    t = B[:, 1] / se
    p = 2 * stats.t.sf(np.abs(t), n - k)
    return B[:, 1], se, p


def main():
    with (QUANT / "report.pg_matrix.tsv").open(encoding="utf-8") as f:
        r = csv.reader(f, delimiter="\t")
        hdr, rows = next(r), list(r)
    sample_cols = hdr[5:]
    acc_by_row = [[a.strip() for a in row[1].split(";") if a.strip()] for row in rows]
    with (DATA / "uniprot_map.tsv").open(encoding="utf-8") as f:
        umap = {x["accession"]: x for x in csv.DictReader(f, delimiter="\t")}

    samples = rd("samples.tsv")
    smap = {s["sample_id"]: s for s in samples if s["layer"] == "PROT"}
    col_sample = [smap[Path(c.replace("\\", "/")).stem] for c in sample_cols]
    case = np.array([i for i, s in enumerate(col_sample) if s["group"] == "Dengue"])
    ctrl = np.array([i for i, s in enumerate(col_sample) if s["group"] == "Normal"])

    raw = np.array([[float(v) if v.strip() else np.nan for v in row[5:]] for row in rows])
    log2 = np.log2(np.where(raw > 0, raw, np.nan))
    med = np.nanmedian(log2, axis=0)
    log2 = log2 - med + np.nanmedian(med)

    gene_rows = defaultdict(list)
    for i, arr in enumerate(acc_by_row):
        syms = sorted({umap[a]["gene"].split(";")[0].strip().upper()
                       for a in arr if a in umap and umap[a]["gene"]})
        if syms and syms[0]:
            gene_rows[syms[0]].append(i)
    genes = sorted(gene_rows)
    with np.errstate(all="ignore"):
        mat = np.array([np.nanmedian(log2[gene_rows[g]], axis=0) for g in genes])
    miss = np.isnan(mat).mean(axis=1)
    keep = miss <= 0.5
    mat, genes = mat[keep], [g for g, k in zip(genes, keep) if k]
    for i in range(mat.shape[0]):
        obs = mat[i][~np.isnan(mat[i])]
        if obs.size:
            mat[i][np.isnan(mat[i])] = np.percentile(obs, 1)
    gi = {g: i for i, g in enumerate(genes)}
    loc = {}
    for g in genes:
        accs = [a for i in gene_rows[g] for a in acc_by_row[i]
                if a in umap and umap[a]["gene"].split(";")[0].strip().upper() == g]
        loc[g] = umap[accs[0]] if accs else {"secreted": "no", "membrane": "no"}

    # Sample-level composition proxy scores (z across all 30 samples, then mean of markers)
    proxies = {}
    for name, markers in [("platelet", PLATELET), ("leukocyte", LEUKOCYTE), ("erythrocyte", ERYTHROCYTE)]:
        present = [g for g in markers if g in gi]
        zr = []
        for g in present:
            v = mat[gi[g]]
            sd = float(np.std(v, ddof=1))
            zr.append((v - np.mean(v)) / sd if sd > 0 else np.zeros_like(v))
        score = np.mean(np.array(zr), axis=0)
        score = (score - np.mean(score)) / np.std(score, ddof=1)
        proxies[name] = score
        t = stats.ttest_ind(score[case], score[ctrl], equal_var=False)
        print(f"proxy {name}: markers={len(present)}, case_mean={score[case].mean():+.2f}, "
              f"ctrl_mean={score[ctrl].mean():+.2f}, t={t.statistic:+.2f}, p={t.pvalue:.3g}")
    X = np.column_stack([np.ones(mat.shape[1]),
                         np.isin(np.arange(mat.shape[1]), case).astype(float),
                         proxies["platelet"], proxies["leukocyte"], proxies["erythrocyte"]])

    full_fc, full_se, full_p = welch(mat, case, ctrl)
    full_q = bh_fdr(full_p)
    sec_idx = np.array([i for i, g in enumerate(genes) if loc[g]["secreted"] == "yes"])
    clean_idx = np.array([i for i in sec_idx if genes[i] not in RESIDUAL])
    sec_fc, sec_se, sec_p = welch(mat[sec_idx], case, ctrl)
    sec_q = bh_fdr(sec_p)
    clean_fc, clean_se, clean_p = welch(mat[clean_idx], case, ctrl)
    clean_q = bh_fdr(clean_p)
    adj_fc, adj_se, adj_p = ols_group(mat[clean_idx], X)
    adj_q = bh_fdr(adj_p)
    # Composition-adjusted DE across ALL genes (for secretory vs non-secretory QC contrast)
    all_adj_fc, all_adj_se, all_adj_p = ols_group(mat, X)
    all_adj_q = bh_fdr(all_adj_p)

    out = []
    for i, g in enumerate(genes):
        s = loc[g]["secreted"]
        rec = {"gene": g, "secreted": s, "residual_marker": "yes" if g in RESIDUAL else "no",
               "log2FC_full": float(full_fc[i]), "q_full": float(full_q[i]),
               "log2FC_all_adj": float(all_adj_fc[i]), "q_all_adj": float(all_adj_q[i]),
               "log2FC_sec": "", "q_sec": "", "log2FC_clean": "", "q_clean": "",
               "log2FC_adj": "", "se_adj": "", "p_adj": "", "q_adj": ""}
        if s == "yes":
            j = int(np.where(sec_idx == i)[0][0])
            rec["log2FC_sec"], rec["q_sec"] = float(sec_fc[j]), float(sec_q[j])
            if g not in RESIDUAL:
                k = int(np.where(clean_idx == i)[0][0])
                rec["log2FC_clean"], rec["q_clean"] = float(clean_fc[k]), float(clean_q[k])
                rec["log2FC_adj"], rec["se_adj"], rec["p_adj"], rec["q_adj"] = (
                    float(adj_fc[k]), float(adj_se[k]), float(adj_p[k]), float(adj_q[k]))
        out.append(rec)
    wr("prot_sensitivity.tsv", out)

    sig_full = int((full_q < 0.05).sum())
    sig_sec = int((sec_q < 0.05).sum())
    sig_clean = int((clean_q < 0.05).sum())
    sig_adj = int((adj_q < 0.05).sum())
    sec_flag = np.array([loc[g]["secreted"] == "yes" for g in genes])
    full_sec_vs_non = stats.mannwhitneyu(
        full_fc[(full_q < 0.05) & sec_flag], full_fc[(full_q < 0.05) & ~sec_flag],
        alternative="greater").pvalue
    adj_sig = all_adj_q < 0.05
    if np.any(adj_sig & sec_flag) and np.any(adj_sig & ~sec_flag):
        adj_sec_vs_non = stats.mannwhitneyu(
            all_adj_fc[adj_sig & sec_flag], all_adj_fc[adj_sig & ~sec_flag],
            alternative="greater").pvalue
    else:
        adj_sec_vs_non = float("nan")
    sig_adj_all = int(adj_sig.sum())
    sig_adj_all_sec = int((adj_sig & sec_flag).sum())
    core = ["LRG1", "SERPING1", "CRP", "SAA1", "CFP", "CFI", "A1BG", "SERPINA3", "SERPINA6", "A2M"]
    result = {
        "n_genes": len(genes), "n_case": len(case), "n_ctrl": len(ctrl),
        "sig_full": sig_full, "sig_sec": sig_sec, "sig_clean": sig_clean, "sig_adj": sig_adj,
        "sig_all_adj": sig_adj_all, "sig_all_adj_sec": sig_adj_all_sec,
        "n_sec": len(sec_idx), "n_clean": len(clean_idx), "n_residual_detected": len([g for g in RESIDUAL if g in gi]),
        "full_sec_vs_non_p": float(full_sec_vs_non), "adj_sec_vs_non_p": float(adj_sec_vs_non),
        "proxies": {k: {"case_mean": float(v[case].mean()), "ctrl_mean": float(v[ctrl].mean()),
                        "p": float(stats.ttest_ind(v[case], v[ctrl], equal_var=False).pvalue)}
                    for k, v in proxies.items()},
        "core": {g: next((r for r in out if r["gene"] == g), None) for g in core},
    }
    (OUT / "p2_enhancement.json").write_text(json.dumps(result, indent=1), encoding="utf-8")

    lines = ["# P2 蛋白组分泌限定与构成混杂敏感性（PXD052720）", "",
             f"- 检测基因 {len(genes)}；分泌 {len(sec_idx)}；分泌且非残留标志物 {len(clean_idx)}；检出残留标志物 {result['n_residual_detected']}/{len(RESIDUAL)}",
             f"- FDR<0.05：全蛋白 {sig_full} → 分泌限定 {sig_sec} → 剔除残留标志物 {sig_clean} → 分泌子集残留代理校正后 {sig_adj}",
             f"- 全基因残留代理校正后显著 {sig_adj_all}（其中分泌 {sig_adj_all_sec}）",
             f"- 分泌 vs 非分泌显著蛋白 log2FC 单侧 Mann-Whitney p：全蛋白 {full_sec_vs_non:.3g} → 全基因校正后 {adj_sec_vs_non:.3g}" + ("（校正后无非分泌显著蛋白，不作比较）" if np.isnan(adj_sec_vs_non) else ""),
             "", "| 代理分值 | 病例均值 | 对照均值 | Welch p |", "|---|---:|---:|---:|"]
    for k, v in result["proxies"].items():
        lines.append(f"| {k} | {v['case_mean']:+.2f} | {v['ctrl_mean']:+.2f} | {v['p']:.3g} |")
    lines += ["", "| 核心急性期蛋白 | 全蛋白 log2FC | 分泌限定 q | 剔除残留 q | 协变量校正 log2FC | 校正 q |",
              "|---|---:|---:|---:|---:|---:|"]
    for g in core:
        r = result["core"][g]
        if r:
            lines.append(f"| {g} | {r['log2FC_full']:+.2f} | {r['q_sec']:.3g} | {r['q_clean']:.3g} | "
                         f"{r['log2FC_adj']:+.2f} | {r['q_adj']:.3g} |")
    (OUT / "p2_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
