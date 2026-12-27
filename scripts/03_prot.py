#!/usr/bin/env python3
"""Proteome layer: UniProt mapping, quantification, case-vs-control DE (PXD052720)."""
from __future__ import annotations

import csv
import time
import urllib.parse
from collections import defaultdict
from pathlib import Path

import numpy as np
import requests
from scipy import stats

BASE = Path(__file__).resolve().parent
OUT = BASE / "out"
QUANT = BASE.parent / "quant"
DATA = BASE / "data"


def bh_fdr(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    n = p.size
    order = np.argsort(p)
    q = np.empty(n, float)
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q[order] = np.clip(ranked, 0, 1)
    return q


def uniprot_annotate(accs: list[str], cache: Path) -> dict[str, dict]:
    if cache.exists():
        with cache.open(encoding="utf-8") as f:
            return {r["accession"]: r for r in csv.DictReader(f, delimiter="\t")}
    accs = sorted(set(a for a in accs if a and a != "NA"))
    result, sess = {}, requests.Session()
    for start in range(0, len(accs), 100):
        batch = accs[start:start + 100]
        q = " OR ".join("accession:" + a for a in batch)
        params = {"query": q, "fields": "accession,gene_primary,protein_name,cc_subcellular_location,length",
                  "format": "tsv", "size": len(batch)}
        url = "https://rest.uniprot.org/uniprotkb/search?" + urllib.parse.urlencode(params)
        for attempt in range(3):
            try:
                r = sess.get(url, timeout=60); r.raise_for_status(); break
            except Exception:
                if attempt == 2:
                    raise
                time.sleep(2)
        for row in csv.DictReader(r.text.splitlines(), delimiter="\t"):
            loc = row.get("Subcellular location [CC]", "")
            result[row["Entry"]] = {
                "accession": row["Entry"], "gene": row.get("Gene Names (primary)", "").strip(),
                "protein": row.get("Protein names", "").strip(), "location": loc,
                "secreted": "yes" if "Secreted" in loc else "no",
                "membrane": "yes" if ("Cell membrane" in loc or "Membrane" in loc) else "no",
                "length": row.get("Length", ""),
            }
    with cache.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["accession", "gene", "protein", "location", "secreted", "membrane", "length"],
                           delimiter="\t")
        w.writeheader(); w.writerows(result.values())
    return result


def main():
    with (QUANT / "report.pg_matrix.tsv").open(encoding="utf-8") as f:
        r = csv.reader(f, delimiter="\t")
        hdr = next(r); rows = list(r)
    sample_cols = hdr[5:]
    acc_by_row = [[a.strip() for a in row[1].split(";") if a.strip()] for row in rows]
    umap = uniprot_annotate([a for arr in acc_by_row for a in arr], DATA / "uniprot_map.tsv")
    print(f"UniProt annotated {len(umap)} accessions")

    samples = list(csv.DictReader((OUT / "samples.tsv").open(encoding="utf-8"), delimiter="\t"))
    smap = {s["sample_id"]: s for s in samples if s["layer"] == "PROT"}
    col_sample = [smap[Path(c.replace("\\", "/")).stem] for c in sample_cols]
    case = [i for i, s in enumerate(col_sample) if s["group"] == "Dengue"]
    ctrl = [i for i, s in enumerate(col_sample) if s["group"] == "Normal"]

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
    mat, genes, miss = mat[keep], [g for g, k in zip(genes, keep) if k], miss[keep]
    for i in range(mat.shape[0]):
        obs = mat[i][~np.isnan(mat[i])]
        if obs.size:
            mat[i][np.isnan(mat[i])] = np.percentile(obs, 1)
    print(f"Genes {len(gene_rows)} -> after missing filter {len(genes)}")

    x, y = mat[:, case], mat[:, ctrl]
    mx, my = np.nanmean(x, axis=1), np.nanmean(y, axis=1)
    vx, vy = np.nanvar(x, axis=1, ddof=1), np.nanvar(y, axis=1, ddof=1)
    nx, ny = len(case), len(ctrl)
    se2 = vx / nx + vy / ny
    t = np.divide(mx - my, np.sqrt(se2), out=np.zeros_like(mx), where=se2 > 0)
    df = np.divide(se2 ** 2, (vx / nx) ** 2 / max(nx - 1, 1) + (vy / ny) ** 2 / max(ny - 1, 1),
                   out=np.full_like(mx, nx + ny - 2), where=se2 > 0)
    p = 2 * stats.t.sf(np.abs(t), df)
    q = bh_fdr(p)
    loc_info = {}
    for g in genes:
        accs = [a for i in gene_rows[g] for a in acc_by_row[i]
                if a in umap and umap[a]["gene"].split(";")[0].strip().upper() == g]
        loc_info[g] = umap[accs[0]] if accs else {"secreted": "no", "membrane": "no", "location": ""}
    out = [{"gene": g, "n_accessions": len(gene_rows[g]), "missing_frac": float(miss[i]),
            "n_case": nx, "n_ctrl": ny, "log2FC": float(mx[i] - my[i]), "se": float(np.sqrt(se2[i])),
            "t": float(t[i]), "p": float(p[i]), "q": float(q[i]),
            "secreted": loc_info[g]["secreted"], "membrane": loc_info[g]["membrane"]}
           for i, g in enumerate(genes)]
    with (OUT / "prot_deg.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]), delimiter="\t")
        w.writeheader(); w.writerows(out)

    sig = [r for r in out if r["q"] < 0.05]
    lines = ["# 蛋白组层结果（03_prot）", "",
             f"数据：PXD052720，{nx} 病例 vs {ny} 正常；UniProt 映射 + 列中位数居中 + 缺失过滤 + 左移填补 + Welch t + BH FDR。", "",
             f"- 蛋白组 {len(rows)}；基因符号 {len(gene_rows)}；通过缺失过滤 {len(genes)}",
             f"- FDR < 0.05：{len(sig)}（上调 {sum(1 for r in sig if r['log2FC']>0)}，下调 {sum(1 for r in sig if r['log2FC']<0)}）",
             f"- 分泌蛋白：{sum(1 for r in sig if r['secreted']=='yes')}/{len(sig)}", ""]
    lines.append("**上调 top15**：" + ", ".join(
        f"{r['gene']}({r['log2FC']:+.2f})" for r in sorted(sig, key=lambda r: -r["log2FC"])[:15]))
    lines.append("**下调 top15**：" + ", ".join(
        f"{r['gene']}({r['log2FC']:+.2f})" for r in sorted(sig, key=lambda r: r["log2FC"])[:15]))
    (OUT / "prot_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
