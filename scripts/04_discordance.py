#!/usr/bin/env python3
"""Core discordance layer: gene concordance, pathway stratification, permutation and
hypergeometric enrichment, secretory/cellular attribution."""
from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path

import numpy as np
from scipy import stats
from scipy.stats import hypergeom

BASE = Path(__file__).resolve().parent
DATA = BASE / "data" / "geo"
OUT = BASE / "out"
RNG = np.random.default_rng(20261226)


def bh_fdr(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    n = p.size
    order = np.argsort(p)
    q = np.empty(n, float)
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q[order] = np.clip(ranked, 0, 1)
    return q


def read_tsv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load_genesets(path: Path) -> dict[str, list[str]]:
    out = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        p = line.split("\t")
        if len(p) < 4:
            continue
        genes = sorted({g.strip().upper() for g in p[2:] if g.strip()})
        if 10 <= len(genes) <= 200:
            out[p[0].strip()] = genes
    return out


def perm_median_p(vals: np.ndarray, bg: np.ndarray, nperm: int = 5000):
    obs = float(np.median(vals))
    idx = RNG.integers(0, bg.size, size=(nperm, len(vals)))
    null = np.median(bg[idx], axis=1)
    return obs, min(1.0, 2 * min((np.sum(null >= obs) + 1) / (nperm + 1),
                                 (np.sum(null <= obs) + 1) / (nperm + 1)))


def main():
    rna, prot, rna_cc = read_tsv(OUT / "rna_meta_deg.tsv"), read_tsv(OUT / "prot_deg.tsv"), read_tsv(OUT / "rna_case_vs_control.tsv")
    rmap, pmap, cmap = ({r["gene"]: r for r in arr} for arr in (rna, prot, rna_cc))
    shared = sorted(set(rmap) & set(pmap))
    rsig = {g for g in shared if float(rmap[g]["q"]) < 0.05}
    psig = {g for g in shared if float(pmap[g]["q"]) < 0.05}
    both = rsig & psig
    quad = Counter()
    for g in both:
        r = "up" if float(rmap[g]["log2FC"]) > 0 else "down"
        p = "up" if float(pmap[g]["log2FC"]) > 0 else "down"
        quad[f"{r}_{p}"] += 1
    conc, disc = quad["up_up"] + quad["down_down"], quad["up_down"] + quad["down_up"]
    fisher = stats.fisher_exact([[conc, disc], [len(rsig) - conc - disc,
                                 len(shared) - len(rsig) - len(psig) + disc]])
    spearman = stats.spearmanr([float(rmap[g]["log2FC"]) for g in shared],
                               [float(pmap[g]["log2FC"]) for g in shared])

    def pathway_table(gs, label, secreted_only=False):
        bg_r = np.array([float(r["log2FC"]) for r in rna], float)
        p_src = [r for r in prot if r["secreted"] == "yes"] if secreted_only else prot
        pmap_local = {r["gene"]: r for r in p_src}
        bg_p = np.array([float(r["log2FC"]) for r in p_src], float)
        med_r, med_p = float(np.median(bg_r)), float(np.median(bg_p))
        cand = []
        for name, genes in gs.items():
            gi = [g for g in genes if g in rmap]
            pi = [g for g in genes if g in pmap_local]
            if len(gi) < 5 or len(pi) < 5:
                continue
            rv = np.array([float(rmap[g]["log2FC"]) for g in gi])
            pv = np.array([float(pmap_local[g]["log2FC"]) for g in pi])
            r_med, r_pp = perm_median_p(rv, bg_r)
            p_med, p_pp = perm_median_p(pv, bg_p)
            ci = [float(cmap[g]["log2FC"]) for g in gi if g in cmap]
            cand.append({
                "library": label, "pathway": name, "n_rna": len(gi), "n_prot": len(pi),
                "rna_med_log2FC": r_med, "rna_effect": r_med - med_r, "rna_perm_p": r_pp,
                "rna_mw_p": stats.mannwhitneyu(rv, bg_r).pvalue,
                "prot_med_log2FC": p_med, "prot_effect": p_med - med_p, "prot_perm_p": p_pp,
                "prot_mw_p": stats.mannwhitneyu(pv, bg_p).pvalue,
                "case_ctrl_med_log2FC": float(np.median(ci)) - med_r if ci else np.nan,
                "prot_secreted_frac": float(np.mean([pmap_local[g]["secreted"] == "yes" for g in pi])),
                "prot_membrane_frac": float(np.mean([pmap_local[g]["membrane"] == "yes" for g in pi])),
            })
        for key, qkey in (("rna_perm_p", "rna_perm_q"), ("prot_perm_p", "prot_perm_q"),
                          ("rna_mw_p", "rna_mw_q"), ("prot_mw_p", "prot_mw_q")):
            q = bh_fdr(np.array([c[key] for c in cand]))
            for c, qq in zip(cand, q):
                c[qkey] = float(qq)
        for c in cand:
            rs = (c["rna_perm_q"] < 0.05) and (abs(c["rna_effect"]) >= 0.25)
            ps = (c["prot_perm_q"] < 0.05) and (abs(c["prot_effect"]) >= 0.25)
            rd, pd = (1 if c["rna_effect"] > 0 else -1), (1 if c["prot_effect"] > 0 else -1)
            c["layer"] = ("Concordant" if rd == pd else "Discordant") if (rs and ps) else (
                "Transcript-only" if rs else ("Protein-only" if ps else "Neither"))
            c["rna_dir"] = "up" if rd > 0 else "down"
            c["prot_dir"] = "up" if pd > 0 else "down"
        return cand

    kegg = load_genesets(DATA / "KEGG_2021_Human.txt")
    react = load_genesets(DATA / "Reactome_2022.txt")
    t_kegg, t_react = pathway_table(kegg, "KEGG_2021_Human"), pathway_table(react, "Reactome_2022")
    t_sec = pathway_table(kegg, "KEGG_2021_Human_SECRETED", secreted_only=True)
    all_path = t_kegg + t_react + t_sec
    with (OUT / "pathway_discordance.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_path[0]), delimiter="\t")
        w.writeheader(); w.writerows(all_path)

    sec_sig = sum(1 for r in prot if float(r["q"]) < 0.05 and r["secreted"] == "yes")
    sec_ns = sum(1 for r in prot if float(r["q"]) >= 0.05 and r["secreted"] == "yes")
    non_sig = sum(1 for r in prot if float(r["q"]) < 0.05 and r["secreted"] == "no")
    non_ns = sum(1 for r in prot if float(r["q"]) >= 0.05 and r["secreted"] == "no")
    or_sec, p_sec = stats.fisher_exact([[sec_sig, sec_ns], [non_sig, non_ns]])
    sec_dir = stats.mannwhitneyu(
        [float(r["log2FC"]) for r in prot if float(r["q"]) < 0.05 and r["secreted"] == "yes"],
        [float(r["log2FC"]) for r in prot if float(r["q"]) < 0.05 and r["secreted"] == "no"],
        alternative="greater")

    MARKERS = {
        "Neutrophil": ["CEACAM8", "MMP8", "LTF", "DEFA4", "CAMP", "MPO", "LCN2", "S100P", "PGLYRP1", "TCN1", "MCEMP1"],
        "Monocyte": ["CD14", "LYZ", "S100A8", "S100A9", "FCGR3A", "VCAN", "CSF3R"],
        "T_cell": ["CD3D", "CD3E", "CD8A", "CD4", "IL7R", "TRAC"],
        "B_cell": ["CD79A", "CD79B", "MS4A1", "CD19"],
        "NK_cell": ["NKG7", "GNLY", "KLRD1", "PRF1"],
        "Platelet": ["PF4", "PPBP", "ITGA2B", "GP9", "TUBB1"],
        "Endothelial": ["PECAM1", "VWF", "ICAM1", "VCAM1", "CDH5"],
    }
    bg = np.array([float(r["log2FC"]) for r in rna])
    modules = []
    for name, genes in MARKERS.items():
        v = np.array([float(rmap[g]["log2FC"]) for g in genes if g in rmap])
        if len(v) >= 3:
            obs, pp = perm_median_p(v, bg, nperm=5000)
            modules.append({"module": name, "n": len(v), "median_log2FC": obs, "perm_p": pp})
    mq = bh_fdr(np.array([m["perm_p"] for m in modules]))
    for m, qq in zip(modules, mq):
        m["perm_q"] = float(qq)

    lines = ["# 转录—蛋白不一致核心结果（04_discordance）", "",
             "**对比轴声明**：RNA = 重症 vs 轻症（全血）；PROT = 病例 vs 正常（血清）。", "",
             "## 1. 基因层一致性", "",
             f"- 共同检测 {len(shared)}；RNA 显著 {len(rsig)}，PROT 显著 {len(psig)}，双显著 {len(both)}",
             f"- 四象限：up/up={quad['up_up']}, up/down={quad['up_down']}, down/up={quad['down_up']}, down/down={quad['down_down']}",
             f"- Fisher OR={fisher.statistic:.3f}, p={fisher.pvalue:.3g}; Spearman rho={spearman.statistic:.3f}, p={spearman.pvalue:.3g}",
             "", "## 2. 通路层分层（BH FDR<0.05 且 |相对效应|>=0.25）", ""]
    for tag, arr in [("KEGG 全蛋白", t_kegg), ("Reactome 全蛋白", t_react), ("KEGG 仅分泌", t_sec)]:
        c = Counter(x["layer"] for x in arr)
        lines.append(f"- {tag}（n={len(arr)}）：" + ", ".join(
            f"{k}={c[k]}" for k in ["Concordant", "Discordant", "Transcript-only", "Protein-only", "Neither"]))
    lines += ["", "## 3. 来源归因", "",
              f"- 分泌富集 Fisher OR={or_sec:.2f}, p={p_sec:.3g}；分泌 vs 非分泌方向 Mann-Whitney p={sec_dir.pvalue:.3g}",
              "- **质控警示**：非分泌细胞内蛋白系统性下调，提示样本构成混杂；生物学解读以分泌限定层为准。", "",
              "| 模块 | 基因数 | 中位 log2FC | 置换 q |", "|---|---:|---:|---:|"]
    for m in modules:
        lines.append(f"| {m['module']} | {m['n']} | {m['median_log2FC']:+.2f} | {m['perm_q']:.3g} |")

    def enrich_table(gs, r_sig, r_bg, p_sig, p_bg, pfc, rfc):
        rows = []
        for name, genes in gs.items():
            g = set(genes)
            a, A = len(g & r_sig & r_bg), len(r_sig & r_bg)
            n_r, N_r = len(g & r_bg), len(r_bg)
            pr = float(hypergeom.sf(a - 1, N_r, A, n_r)) if A and n_r else 1.0
            c, C = len(g & p_sig & p_bg), len(p_sig & p_bg)
            n_p, N_p = len(g & p_bg), len(p_bg)
            pp = float(hypergeom.sf(c - 1, N_p, C, n_p)) if C and n_p else 1.0
            rdir = (1 if np.median([rfc[x] for x in g & r_sig & r_bg]) > 0 else -1) if a else 0
            pdir = (1 if np.median([pfc[x] for x in g & p_sig & p_bg]) > 0 else -1) if c else 0
            rows.append({"pathway": name, "rna_hits": a, "rna_bg_in_pathway": n_r, "rna_p": pr,
                         "rna_dir": "up" if rdir > 0 else ("down" if rdir < 0 else "NA"),
                         "prot_hits": c, "prot_bg_in_pathway": n_p, "prot_p": pp,
                         "prot_dir": "up" if pdir > 0 else ("down" if pdir < 0 else "NA")})
        for key, qkey in (("rna_p", "rna_q"), ("prot_p", "prot_q")):
            q = bh_fdr(np.array([x[key] for x in rows]))
            for x, qq in zip(rows, q):
                x[qkey] = float(qq)
        for x in rows:
            rs, ps = x["rna_p"] < 0.05, x["prot_p"] < 0.05
            x["layer"] = ("Concordant" if x["rna_dir"] == x["prot_dir"] else "Discordant") if (rs and ps) else (
                "Transcript-only" if rs else ("Protein-only" if ps else "Neither"))
        return rows

    rfc, pfc = ({r["gene"]: float(r["log2FC"]) for r in arr} for arr in (rna, prot))
    r_sig = {g for g in rfc if float(rmap[g]["q"]) < 0.05}
    p_sig = {g for g in pfc if float(pmap[g]["q"]) < 0.05 and abs(pfc[g]) > 1 and pmap[g]["secreted"] == "yes"}
    p_bg = {g for g in pfc if pmap[g]["secreted"] == "yes"}
    t_enr = enrich_table(kegg, r_sig, set(rfc), p_sig, p_bg, pfc, rfc)
    with (OUT / "pathway_enrichment.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(t_enr[0]), delimiter="\t")
        w.writeheader(); w.writerows(t_enr)
    ce = Counter(x["layer"] for x in t_enr)
    lines += ["", "## 4. 超几何富集（探索性）", "",
              f"- RNA 显著 {len(r_sig)}；PROT 分泌显著 {len(p_sig)}/{len(p_bg)}",
              "- KEGG 名义 p 分层：" + ", ".join(
                  f"{k}={ce[k]}" for k in ["Concordant", "Discordant", "Transcript-only", "Protein-only", "Neither"]),
              f"- BH q<0.05：RNA={sum(1 for x in t_enr if x['rna_q']<0.05)}，PROT={sum(1 for x in t_enr if x['prot_q']<0.05)}",
              "", "| 通路 | 分层 | RNA hits | RNA p (q) | RNA 方向 | PROT hits | PROT p (q) | PROT 方向 |",
              "|---|---|---:|---|---:|---|---:|---|"]
    for x in sorted([z for z in t_enr if z["layer"] != "Neither"], key=lambda z: min(z["rna_p"], z["prot_p"]))[:20]:
        lines.append(f"| {x['pathway']} | {x['layer']} | {x['rna_hits']} | "
                     f"{x['rna_p']:.3g} ({x['rna_q']:.3g}) | {x['rna_dir']} | {x['prot_hits']} | "
                     f"{x['prot_p']:.3g} ({x['prot_q']:.3g}) | {x['prot_dir']} |")
    lines.append("")
    (OUT / "discordance_summary.md").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
