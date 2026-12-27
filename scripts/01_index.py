#!/usr/bin/env python3
"""Build a unified, auditable sample index for the dengue cross-cohort analysis."""
from __future__ import annotations

import csv
import gzip
import re
from collections import Counter
from pathlib import Path

BASE = Path(__file__).resolve().parent
GEO = BASE / "data" / "geo"
OUT = BASE / "out"
PARENT = BASE.parent
OUT.mkdir(exist_ok=True)

GEO_COHORTS = {
    "GSE43777_GPL570": ("GPL570", "GSE43777", "whole blood"),
    "GSE43777_GPL201": ("GPL201", "GSE43777", "whole blood"),
    "GSE25001": ("GPL6104", "GSE25001", "whole blood"),
    "GSE51808": ("GPL13158", "GSE51808", "whole blood"),
    "GSE38246": ("GPL15615", "GSE38246", "PBMC"),
    "GSE25226": ("GPL5621", "GSE25226", "whole blood"),
}
PRIMARY_RNA = {"GSE43777_GPL570", "GSE25001", "GSE51808"}
SENSITIVITY_RNA = {"GSE43777_GPL201"}

FIELDS = [
    "layer", "cohort", "accession", "sample_id", "title", "group", "severity_class",
    "phase", "day", "patient_id", "tissue", "platform", "pooled", "included_primary",
    "inclusion_note", "source_file",
]


def _strip(v: str) -> str:
    return (v or "").strip().strip('"').strip()


def parse_geo_header(path: Path) -> dict[str, list[str]]:
    hdr: dict[str, list[str]] = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        r = csv.reader(f, delimiter="\t", quotechar='"')
        for row in r:
            if not row:
                continue
            if row[0] == "!series_matrix_table_begin":
                break
            if row[0].startswith("!Sample_"):
                hdr.setdefault(row[0], []).append(row[1:])
    return hdr


def _kv(values: list[str]) -> dict[str, str]:
    out: dict[str, str] = {}
    for v in values:
        v = _strip(v)
        if ":" in v:
            k, val = v.split(":", 1)
            k = k.strip().lower()
            if k and k not in out:
                out[k] = val.strip()
    return out


def _severity(group: str) -> str:
    g = group.upper()
    if g in ("DSS", "DHF"):
        return "Severe"
    if g == "DF":
        return "Mild"
    if g in ("HEALTHY", "CONTROL", "NORMAL"):
        return "Control"
    return "NA"


def parse_geo_cohort(key: str, platform: str, series: str, tissue: str) -> list[dict]:
    path = GEO / f"{key}_series_matrix.txt.gz"
    hdr = parse_geo_header(path)
    gsms = [_strip(x) for x in hdr["!Sample_geo_accession"][0]]
    titles = [_strip(x) for x in hdr["!Sample_title"][0]]
    chars = hdr.get("!Sample_characteristics_ch1", [])
    rows = []
    for i in range(len(gsms)):
        kv = _kv([c[i] for c in chars if i < len(c)])
        title = titles[i]
        alltext = " ".join([title, kv.get("disease state", ""), kv.get("status", ""),
                            kv.get("severity", ""), kv.get("disease", "")])
        if re.search(r"dengue shock syndrome|\bDSS\b", alltext, re.I):
            group = "DSS"
        elif re.search(r"dengue hemorrhagic fever|\bDHF\b", alltext, re.I):
            group = "DHF"
        elif re.search(r"dengue fever|\bDF\b|\bDF1\b|\bDF2\b|uncomplicated dengue", alltext, re.I):
            group = "DF"
        elif re.search(r"\bhealthy\b|\bnormal\b|\bcontrol\b", alltext, re.I):
            group = "Healthy" if re.search(r"healthy", alltext, re.I) else "Control"
        elif re.search(r"convalesc", alltext, re.I):
            group = "Convalescent"
        else:
            group = "NA"
        phase = ""
        if re.search(r"convalesc|follow[\s_-]?up", alltext, re.I):
            phase = "Convalescent"
        elif re.search(r"early acute|acute", alltext, re.I) or kv.get("phase", "").lower().startswith(("early", "late")):
            phase = "Acute"
        elif kv.get("stage", "").upper() in ("G1", "G2", "G3", "G4", "G5", "G6"):
            phase = "Acute"
        elif kv.get("stage", "").upper() == "G7":
            phase = "Convalescent"
        day = kv.get("day of illness", kv.get("day of fever relative to defervescence",
                     kv.get("fever days or defervescent (df) days", "")))
        patient = kv.get("patient", kv.get("patient no.", kv.get("subject id", "")))
        included = key in PRIMARY_RNA
        note = "primary meta cohort" if included else (
            "platform sensitivity (same patients as GPL570)" if key in SENSITIVITY_RNA
            else "excluded: platform has no GEO gene-symbol annotation")
        rows.append({
            "layer": "RNA", "cohort": key, "accession": series, "sample_id": gsms[i],
            "title": title, "group": group, "severity_class": _severity(group),
            "phase": phase, "day": day, "patient_id": patient, "tissue": tissue,
            "platform": platform, "pooled": "no", "included_primary": "yes" if included else "no",
            "inclusion_note": note, "source_file": path.name,
        })
    return rows


def parse_pride() -> list[dict]:
    sdrf = PARENT / "sdrf" / "PXD052720.sdrf.tsv"
    rows = list(csv.DictReader(
        [l for l in sdrf.read_text(encoding="utf-8", errors="replace").splitlines() if l.strip()],
        delimiter="\t"))
    out = []
    for r in rows:
        fname = _strip(r.get("comment[data file]", ""))
        disease = _strip(r.get("characteristics[disease]", ""))
        group = "Dengue" if "dengue" in disease.lower() else ("Normal" if "normal" in disease.lower() else "NA")
        out.append({
            "layer": "PROT", "cohort": "PXD052720", "accession": "PXD052720",
            "sample_id": Path(fname).stem, "title": _strip(r.get("assay name", "")),
            "group": group, "severity_class": "Control" if group == "Normal" else "Case",
            "phase": "", "day": "", "patient_id": "",
            "tissue": _strip(r.get("characteristics[organism part]", "")),
            "platform": "Orbitrap Exploris 480 (DIA)", "pooled": "no",
            "included_primary": "yes", "inclusion_note": "primary proteome cohort (case vs control)",
            "source_file": sdrf.name,
        })
    return out


def main():
    rows = []
    for key, (platform, series, tissue) in GEO_COHORTS.items():
        rows.extend(parse_geo_cohort(key, platform, series, tissue))
    rows.extend(parse_pride())
    with (OUT / "samples.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t")
        w.writeheader(); w.writerows(rows)
    lines = ["# 样本索引核查（01_index）", "",
             "| 队列 | 层 | 平台 | 样本 | 分组分布 | 纳入主分析 |",
             "|---|---|---|---:|---|---|"]
    for cohort in list(GEO_COHORTS) + ["PXD052720"]:
        sub = [r for r in rows if r["cohort"] == cohort]
        c = Counter(r["group"] for r in sub)
        inc = "是" if sub and sub[0]["included_primary"] == "yes" else "否"
        lines.append(f"| {cohort} | {sub[0]['layer']} | {sub[0]['platform']} | {len(sub)} | "
                     + ", ".join(f"{k}={v}" for k, v in c.most_common()) + f" | {inc} |")
    (OUT / "index_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
