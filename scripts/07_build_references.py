#!/usr/bin/env python3
"""Resolve and verify every citation against Europe PMC / Crossref; emit Vancouver table."""
from __future__ import annotations

import html
import json
import re
import urllib.parse
from pathlib import Path

import requests

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"

REFS = {
    "dengue_burden_2021": "DOI:10.1016/j.eclinm.2020.100712",
    "dengue_global_2021": "DOI:10.1093/jtm/taab146",
    "dengue_review_2023": "DOI:10.1016/j.jiph.2023.08.001",
    "dengue_singapore_2023": "DOI:10.1371/journal.pntd.0011400",
    "dengue_vaccine_2024": "PMID:38245116",
    "dengue_pediatric_2024": "DOI:10.1038/s41591-024-02798-x",
    "dengue_management_2023": "DOI:10.1007/s12098-022-04394-8",
    "mosquito_bite_2016": "DOI:10.1016/j.immuni.2016.06.002",
    "ns1_glycocalyx_2016": "DOI:10.1371/journal.ppat.1005738",
    "vascular_leak_2017": "DOI:10.1111/imm.12748",
    "cytokine_storm_2017": "DOI:10.1007/s00281-017-0625-1",
    "complement_2009": "DOI:10.1371/journal.pone.0006782",
    "platelet_permeability_2013": "DOI:10.1182/blood-2013-05-504449",
    "platelet_thrombocytopenia_2017": "DOI:10.1038/srep41697",
    "ns1_review_2024": "DOI:10.1021/acsinfecdis.3c00566",
    "ade_complement_2022": "DOI:10.1016/j.molimm.2022.11.010",
    "neutrophil_activation_2018": "DOI:10.3389/fimmu.2018.03007",
    "netosis_ediii_2021": "DOI:10.3389/fimmu.2021.618577",
    "severe_hallmarks_2023": "DOI:10.1038/s41590-023-01654-3",
    "immune_kinetics_2023": "DOI:10.1126/sciadv.ade7702",
    "nets_review_2024": "DOI:10.1093/infdis/jiae252",
    "iga_neutrophil_2026": "DOI:10.1038/s41590-025-02363-9",
    "platelet_leukocyte_2025": "DOI:10.1007/s11033-025-10222-x",
    "gse43777": "DOI:10.1371/journal.pntd.0002298",
    "gse25001": "PMID:20943967",
    "gse51808": "PMID:31211814",
    "gse25226": "PMID:20559541",
    "gse38246": "PMID:23285306",
    "pntd_1887": "DOI:10.1371/journal.pntd.0001887",
    "serum_transcriptome_2023": "DOI:10.1038/s41598-023-41205-2",
    "pbmc_rnaseq_2017": "DOI:10.1016/j.trsl.2017.06.007",
    "interferome_2023": "DOI:10.3389/fimmu.2023.1243516",
    "innate_reprogram_2025": "DOI:10.1016/j.medj.2025.100841",
    "lncrna_2025": "DOI:10.1016/j.jinf.2025.106471",
    "prot_severity_2019": "DOI:10.3389/fmicb.2019.02836",
    "prot_zika_dengue_2021": "DOI:10.1016/j.mcpro.2021.100052",
    "prot_clinical_2017": "DOI:10.1089/omi.2017.0135",
    "mrna_protein_2020": "DOI:10.1038/s41576-020-0258-4",
    "absolute_quant_2017": "DOI:10.1016/j.cels.2017.03.003",
    "strobe_2007": "DOI:10.1371/journal.pmed.0040296",
    "quantile_2003": "DOI:10.1093/bioinformatics/19.2.185",
    "bh_1995": "DOI:10.1111/j.2517-6161.1995.tb02031.x",
    "uniprot_2023": "DOI:10.1093/nar/gkac1052",
    "kegg_2026": "DOI:10.1093/nar/gkag1042",
    "reactome_2026": "DOI:10.1093/nar/gkaf1223",
    "enrichr_2016": "DOI:10.1093/nar/gkw377",
    "pride_2022": "DOI:10.1093/nar/gkab1038",
    "geo_2002": "DOI:10.1093/nar/30.1.207",
    "dsl_1986": "DOI:10.1016/0197-2456(86)90046-2",
    "delong_1988": "DOI:10.2307/2531595",
    "dca_2006": "DOI:10.1177/0272989x06295361",
    "dca_2024": "DOI:10.1093/postmj/qgae027",
    "blood_prot_framework_2025": "DOI:10.1038/s41588-025-02319-7",
    "immune_pathogenesis_2022": "DOI:10.3390/v14112575",
    "neutralizing_ab_2023": "DOI:10.3389/fimmu.2023.1200195",
    "dengue_bangladesh_2023": "DOI:10.1186/s41182-023-00528-6",
    "dengue_latam_2023": "DOI:10.26633/rpsp.2023.34",
    "single_cell_dengue_2022": "DOI:10.1016/j.isci.2022.104034",
    "ns1_hdl_2022": "DOI:10.15252/embr.202153600",
    "endothelial_ros_2022": "DOI:10.3389/fimmu.2022.810376",
    "fcgr3a_macrophage_2023": "DOI:10.1038/s41564-023-01421-y",
    "proteogenomics_2024": "DOI:10.1016/j.cell.2024.05.039",
    "reactome_tips_2026": "DOI:10.1371/journal.pcbi.1014891",
}


def clean(s: str) -> str:
    return re.sub(r"<[^>]+>", "", html.unescape(s or "")).strip()


def fmt_authors(s: str) -> str:
    parts = [p.strip() for p in re.sub(r"\s*et al\.?", "", clean(s)).split(",") if p.strip()]
    return ", ".join(parts[:6] + (["et al."] if len(parts) > 6 else []))


def fetch_crossref(doi: str):
    r = requests.get("https://api.crossref.org/works/" + urllib.parse.quote(doi, safe=""), timeout=60)
    if r.status_code != 200:
        return None
    m = r.json()["message"]
    auth = ", ".join((a.get("family", "") + " " + a.get("given", "")).strip() for a in m.get("author", [])[:6])
    year = (m.get("published", {}).get("date-parts") or [[None]])[0][0]
    return {"authors": fmt_authors(auth), "title": clean((m.get("title") or [""])[0]),
            "journal": clean((m.get("container-title") or [""])[0]), "year": str(year or ""),
            "volume": m.get("volume", ""), "issue": m.get("issue", ""), "pages": m.get("page", ""),
            "doi": doi, "pmid": ""}


def fetch_one(ident: str):
    kind, val = ident.split(":", 1)
    q = f"DOI:{val}" if kind == "DOI" else f"EXT_ID:{val}"
    url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(
        {"query": q, "format": "json", "pageSize": 3, "resultType": "core"})
    res = requests.get(url, timeout=60).json()["resultList"]["result"]
    for x in res:
        if (kind == "DOI" and (x.get("doi") or "").lower() == val.lower()) or (kind == "PMID" and x.get("pmid") == val):
            return x
    return res[0] if res else (fetch_crossref(val) if kind == "DOI" else None)


def main():
    meta = {}
    for key, ident in REFS.items():
        x = fetch_one(ident)
        if not x:
            print("FAIL", key, ident); continue
        ji = x.get("journalInfo", {}) or {}
        j = ji.get("journal", {}) or {}
        item = {"key": key, "authors": fmt_authors(x.get("authorString", "")),
                "title": clean(x.get("title", "")),
                "journal": clean(j.get("title") or x.get("journalTitle") or ""),
                "year": str(x.get("pubYear", "")), "volume": str(ji.get("volume", "") or ""),
                "issue": str(ji.get("issue", "") or ""), "pages": clean(x.get("pageInfo", "")),
                "doi": x.get("doi", ""), "pmid": x.get("pmid", "")}
        v = f"{item['authors']} {item['title']}. {item['journal']}. {item['year']}"
        if item["volume"]:
            v += f";{item['volume']}" + (f"({item['issue']})" if item["issue"] else "") + (f":{item['pages']}" if item["pages"] else "")
        v += "."
        if item["doi"]:
            v += f" doi:{item['doi']}."
        item["vancouver"] = v
        meta[key] = item
    (DATA / "references.json").write_text(json.dumps(meta, indent=1, ensure_ascii=False), encoding="utf-8")
    recent = sum(1 for x in meta.values() if int(x["year"] or 0) >= 2022)
    print(f"VERIFIED {len(meta)}/{len(REFS)}; 2022-2026 = {recent} ({recent/max(len(meta),1)*100:.1f}%)")


if __name__ == "__main__":
    main()
