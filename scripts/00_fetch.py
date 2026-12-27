#!/usr/bin/env python3
"""Download all external raw inputs (GEO, GPL annotation, gene sets, PRIDE SDRF/quant)."""
from pathlib import Path
import requests

BASE = Path(__file__).resolve().parent
DATA = BASE / "data" / "geo"
ANNOT = BASE / "data" / "annot"
SDRF = BASE.parent / "sdrf"
QUANT = BASE.parent / "quant"
for d in (DATA, ANNOT, SDRF, QUANT):
    d.mkdir(parents=True, exist_ok=True)

FILES = {
    "GSE43777_GPL570": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43777/matrix/GSE43777-GPL570_series_matrix.txt.gz",
    "GSE43777_GPL201": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43777/matrix/GSE43777-GPL201_series_matrix.txt.gz",
    "GSE25001": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE25nnn/GSE25001/matrix/GSE25001_series_matrix.txt.gz",
    "GSE38246": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE38nnn/GSE38246/matrix/GSE38246_series_matrix.txt.gz",
    "GSE51808": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE51nnn/GSE51808/matrix/GSE51808_series_matrix.txt.gz",
    "GSE25226": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE25nnn/GSE25226/matrix/GSE25226_series_matrix.txt.gz",
}
ANNOT_FILES = {
    "GPL570": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
    "GPL201": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL201/annot/GPL201.annot.gz",
    "GPL6104": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6104/annot/GPL6104.annot.gz",
    "GPL13158": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL13nnn/GPL13158/annot/GPL13158.annot.gz",
}
GENESETS = {
    "KEGG_2021_Human": "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=KEGG_2021_Human",
    "Reactome_2022": "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=Reactome_2022",
}
EXTRA = {
    SDRF / "PXD052720.sdrf.tsv": "https://ftp.pride.ebi.ac.uk/pride/data/archive/2024/08/PXD052720/PXD052720_community_annotated.sdrf.tsv",
    QUANT / "report.pg_matrix.tsv": "https://ftp.pride.ebi.ac.uk/pride/data/archive/2024/08/PXD052720/report.pg_matrix.tsv",
}


def _download(url, dest, min_bytes=100_000):
    if dest.exists() and dest.stat().st_size > min_bytes:
        print(f"SKIP {dest.name}")
        return
    with requests.get(url, stream=True, timeout=180) as r:
        r.raise_for_status()
        with dest.open("wb") as f:
            for chunk in r.iter_content(1 << 20):
                if chunk:
                    f.write(chunk)
    print(f"OK   {dest.name} ({dest.stat().st_size/1e6:.2f} MB)")


def main():
    for key, url in FILES.items():
        _download(url, DATA / f"{key}_series_matrix.txt.gz")
    for gpl, url in ANNOT_FILES.items():
        _download(url, ANNOT / f"{gpl}.annot.gz")
    for name, url in GENESETS.items():
        _download(url, DATA / f"{name}.txt", min_bytes=10_000)
    for dest, url in EXTRA.items():
        _download(url, dest, min_bytes=5_000)


if __name__ == "__main__":
    main()
