#!/usr/bin/env python3
"""Transcriptome layer: per-cohort differential expression and fixed-effect meta-analysis."""
from __future__ import annotations

import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

BASE = Path(__file__).resolve().parent
GEO = BASE / "data" / "geo"
ANNOT = BASE / "data" / "annot"
OUT = BASE / "out"

COHORTS = ["GSE43777_GPL570", "GSE25001", "GSE51808"]
SENSITIVITY = ["GSE43777_GPL201"]
PLATFORM = {"GSE43777_GPL570": "GPL570", "GSE43777_GPL201": "GPL201",
            "GSE25001": "GPL6104", "GSE51808": "GPL13158"}


def bh_fdr(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    n = p.size
    order = np.argsort(p)
    q = np.empty(n, float)
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q[order] = np.clip(ranked, 0, 1)
    return q


def load_annot(gpl: str) -> dict[str, str]:
    with gzip.open(ANNOT / f"{gpl}.annot.gz", "rt", encoding="utf-8", errors="replace") as f:
        r = csv.reader(f, delimiter="\t")
        header = None
        for row in r:
            if row and row[0] == "ID":
                header = row
                break
        if header is None:
            return {}
        ix_id, ix_sym = header.index("ID"), header.index("Gene symbol")
        out = {}
        for row in r:
            if len(row) <= max(ix_id, ix_sym):
                continue
            sym = row[ix_sym].strip()
            if not sym or sym in ("---", "NA", "null"):
                continue
            sym = re.split(r"\s*///\s*|\s*;\s*|,", sym)[0].strip().upper()
            if sym:
                out[row[ix_id].strip()] = sym
    return out


def load_matrix(key: str) -> tuple[list[str], np.ndarray]:
    ids, cols, data = [], [], []
    with gzip.open(GEO / f"{key}_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as f:
        r = csv.reader(f, delimiter="\t", quotechar='"')
        began = False
        for row in r:
            if not row:
                continue
            if row[0] == "!series_matrix_table_begin":
                began = True
                cols = [c.strip('"') for c in row[1:]]
                continue
            if row[0] == "!series_matrix_table_end":
                break
            if began:
                ids.append(row[0].strip('"'))
                vals = []
                for v in row[1:]:
                    try:
                        vals.append(float(v))
                    except (ValueError, TypeError):
                        vals.append(np.nan)
                data.append(vals)
    mat = np.array(data, dtype=float)
    if np.nanpercentile(mat, 99) > 100:
        mat = np.log2(np.maximum(mat, 1.0))
    return ids, mat


def quantile_normalize(mat: np.ndarray) -> np.ndarray:
    valid = ~np.isnan(mat).all(axis=1)
    m = mat[valid]
    mean_q = np.mean(np.sort(m, axis=0), axis=1)
    out = np.full_like(m, np.nan)
    for j in range(m.shape[1]):
        order = np.argsort(m[:, j], kind="mergesort")
        ranks = np.empty_like(order)
        ranks[order] = np.arange(m.shape[0])
        out[:, j] = mean_q[ranks]
    res = np.full_like(mat, np.nan)
    res[valid] = out
    return res


def collapse_genes(ids: list[str], mat: np.ndarray, gpl: str):
    amap = load_annot(gpl)
    groups = defaultdict(list)
    for i, pid in enumerate(ids):
        sym = amap.get(pid)
        if sym:
            groups[sym].append(i)
    genes = sorted(groups)
    out = np.full((len(genes), mat.shape[1]), np.nan)
    nprobe = {}
    for k, g in enumerate(genes):
        with np.errstate(all="ignore"):
            out[k] = np.nanmean(mat[groups[g]], axis=0)
        nprobe[g] = len(groups[g])
    return out, genes, nprobe


def day_num(s: str) -> float:
    if not s:
        return 999.0
    m = re.search(r"-?\d+", s.lower())
    return float(m.group(0)) if m else 999.0


def choose_one_per_patient(samples: list[dict]) -> list[dict]:
    by_pat = defaultdict(list)
    for s in samples:
        by_pat[s["patient_id"] or s["sample_id"]].append(s)
    chosen = []
    for pat, arr in by_pat.items():
        acute = [s for s in arr if s["phase"] != "Convalescent" and s["severity_class"] in ("Mild", "Severe")]
        pool = acute if acute else [s for s in arr if s["severity_class"] in ("Mild", "Severe")]
        if not pool:
            continue
        pool.sort(key=lambda s: (abs(day_num(s["day"])), s["sample_id"]))
        chosen.append(pool[0])
    return chosen


def de_test(mat, a_idx, b_idx, genes, nprobe, cohort, contrast):
    x, y = mat[:, a_idx], mat[:, b_idx]
    keep = ((~np.isnan(x)).sum(axis=1) >= max(3, int(0.6 * len(a_idx)))) & \
           ((~np.isnan(y)).sum(axis=1) >= max(3, int(0.6 * len(b_idx))))
    mx, my = np.nanmean(x, axis=1), np.nanmean(y, axis=1)
    vx, vy = np.nanvar(x, axis=1, ddof=1), np.nanvar(y, axis=1, ddof=1)
    nx, ny = len(a_idx), len(b_idx)
    se2 = vx / nx + vy / ny
    t = np.divide(mx - my, np.sqrt(se2), out=np.zeros_like(mx), where=se2 > 0)
    df = np.divide(se2 ** 2, (vx / nx) ** 2 / max(nx - 1, 1) + (vy / ny) ** 2 / max(ny - 1, 1),
                   out=np.full_like(mx, nx + ny - 2), where=se2 > 0)
    p = 2 * stats.t.sf(np.abs(t), df)
    q = bh_fdr(p)
    return [{
        "cohort": cohort, "contrast": contrast, "gene": genes[i],
        "n_probes": nprobe[genes[i]], "n_num": nx, "n_den": ny,
        "log2FC": float(mx[i] - my[i]), "se": float(np.sqrt(se2[i])),
        "t": float(t[i]), "p": float(p[i]), "q": float(q[i]),
    } for i in np.where(keep)[0]]


def main():
    samples = list(csv.DictReader((OUT / "samples.tsv").open(encoding="utf-8"), delimiter="\t"))
    all_cohort, meta_inputs = [], []
    for key in COHORTS + SENSITIVITY:
        ids, mat = load_matrix(key)
        mat = quantile_normalize(mat)
        mat, genes, nprobe = collapse_genes(ids, mat, PLATFORM[key])
        full = [s for s in samples if s["cohort"] == key]
        idx = {s["sample_id"]: i for i, s in enumerate(full)}
        sub = choose_one_per_patient(full)
        severe = [idx[s["sample_id"]] for s in sub if s["severity_class"] == "Severe"]
        mild = [idx[s["sample_id"]] for s in sub if s["severity_class"] == "Mild"]
        rows = de_test(mat, severe, mild, genes, nprobe, key, "Severe_vs_Mild")
        all_cohort.extend(rows)
        print(f"{key}: matrix {mat.shape}, patients {len(sub)} (Severe={len(severe)}, Mild={len(mild)}), genes {len(rows)}")
        if key in COHORTS:
            meta_inputs.append({r["gene"]: r for r in rows})
        if key == "GSE51808":
            case = [idx[s["sample_id"]] for s in full if s["severity_class"] in ("Mild", "Severe")]
            ctrl = [idx[s["sample_id"]] for s in full if s["severity_class"] == "Control"]
            cc = de_test(mat, case, ctrl, genes, nprobe, key, "Case_vs_Control")
            all_cohort.extend(cc)
            with (OUT / "rna_case_vs_control.tsv").open("w", encoding="utf-8", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(cc[0]), delimiter="\t")
                w.writeheader(); w.writerows(cc)

    with (OUT / "rna_cohort_deg.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_cohort[0]), delimiter="\t")
        w.writeheader(); w.writerows(all_cohort)

    common = set(meta_inputs[0])
    for d in meta_inputs[1:]:
        common &= set(d)
    rows = []
    for g in sorted(common):
        recs = [d[g] for d in meta_inputs]
        w = np.array([1.0 / max(r["se"], 0.05) ** 2 for r in recs])
        fc = np.array([r["log2FC"] for r in recs])
        pooled = float(np.sum(w * fc) / np.sum(w))
        se = float(np.sqrt(1.0 / np.sum(w)))
        p = 2 * stats.norm.sf(abs(pooled / se))
        Q = float(np.sum(w * (fc - pooled) ** 2))
        Qp = float(stats.chi2.sf(Q, len(recs) - 1))
        i2 = max(0.0, (Q - (len(recs) - 1)) / Q) * 100 if Q > 0 else 0.0
        rows.append({"gene": g, "k": len(recs), "log2FC": pooled, "se": se, "z": pooled / se,
                     "p": p, "Q": Q, "Q_p": Qp, "I2_pct": i2,
                     "log2FC_GSE43777": recs[0]["log2FC"], "log2FC_GSE25001": recs[1]["log2FC"],
                     "log2FC_GSE51808": recs[2]["log2FC"]})
    q = bh_fdr(np.array([r["p"] for r in rows]))
    for r, qq in zip(rows, q):
        r["q"] = float(qq)
    with (OUT / "rna_meta_deg.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(rows)

    sig = [r for r in rows if r["q"] < 0.05]
    up = sum(1 for r in sig if r["log2FC"] > 0)
    lines = ["# 转录组层结果（02_rna）", "",
             "对照：Severe (DHF/DSS) vs Mild (DF)；每患者仅保留 1 个急性期样本；逆方差固定效应 meta + BH FDR。", "",
             f"- Meta 检验基因数：{len(rows)}",
             f"- FDR < 0.05：{len(sig)}（重症上调 {up}，下调 {len(sig)-up}）",
             f"- |log2FC| > 0.5 且 FDR < 0.05：{sum(1 for r in sig if abs(r['log2FC']) > 0.5)}", ""]
    lines.append("**上调 top15**：" + ", ".join(
        f"{r['gene']}({r['log2FC']:+.2f})" for r in sorted(sig, key=lambda r: -r["log2FC"])[:15]))
    lines.append("**下调 top15**：" + ", ".join(
        f"{r['gene']}({r['log2FC']:+.2f})" for r in sorted(sig, key=lambda r: r["log2FC"])[:15]))
    (OUT / "rna_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
