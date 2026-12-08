"""Download the open-access PDFs listed in docs/references/README.md.

Usage:  python scripts/fetch_references.py
Already-downloaded files are skipped. Sources tried in order: Europe PMC,
PubMed Central, Unpaywall, bioRxiv. Exits non-zero if any paper is missing.
"""

import json
import sys
import urllib.parse
import urllib.request
from pathlib import Path

OUT = Path(__file__).resolve().parent.parent / "docs" / "references"
EMAIL = "samzirbo@users.noreply.github.com"  # Unpaywall asks for a contact address
UA = "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/131.0 Safari/537.36"

PAPERS = {
    "danis2025_phenopacket-corpus.pdf": "10.1016/j.xhgg.2024.100371",
    "brechtmann2023_functional-gene-embeddings.pdf": "10.1093/nargab/lqad095",
    "tabares2026_gene-embedding-hub.pdf": "10.64898/2026.10.29.762818",
    "kohler2009_semantic-similarity-ontologies.pdf": "10.1016/j.ajhg.2009.09.003",
    "coleman2025_semantic-similarity-algorithms.pdf": "10.1101/2025.11.17.688933",
    "smedley2015_exomiser.pdf": "10.1038/nprot.2015.124",
    "smedley2013_phenodigm.pdf": "10.1093/database/bat025",
    "robinson2020_lirical.pdf": "10.1016/j.ajhg.2020.06.021",
}


def get(url, timeout=60):
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "*/*"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def candidates(doi):
    q = urllib.parse.quote(f'DOI:"{doi}"')
    try:
        hits = json.loads(get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={q}&format=json"))
        for hit in hits.get("resultList", {}).get("result", []):
            if pmcid := hit.get("pmcid"):
                yield f"https://europepmc.org/articles/{pmcid}?pdf=render"
                yield f"https://www.ncbi.nlm.nih.gov/pmc/articles/{pmcid}/pdf/"
    except Exception as e:
        print(f"  europepmc lookup failed: {e}")
    try:
        info = json.loads(get(f"https://api.unpaywall.org/v2/{doi}?email={EMAIL}"))
        for loc in info.get("oa_locations") or []:
            if loc.get("url_for_pdf"):
                yield loc["url_for_pdf"]
    except Exception as e:
        print(f"  unpaywall lookup failed: {e}")
    if doi.startswith(("10.1101/", "10.64898/")):
        for v in ("v1", "v2"):
            yield f"https://www.biorxiv.org/content/{doi}{v}.full.pdf"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    missing = []
    for name, doi in PAPERS.items():
        target = OUT / name
        if target.exists():
            print(f"skip   {name}")
            continue
        for url in candidates(doi):
            try:
                data = get(url)
            except Exception as e:
                print(f"  {url} -> {e}")
                continue
            if data[:4] == b"%PDF":
                target.write_bytes(data)
                print(f"ok     {name}  ({len(data) // 1024} KB from {url})")
                break
            print(f"  {url} -> not a PDF")
        else:
            print(f"MISSING {name}  (https://doi.org/{doi})")
            missing.append(name)
    if missing:
        print(f"\n{len(missing)} paper(s) need a manual download: {', '.join(missing)}")
        sys.exit(1)


if __name__ == "__main__":
    main()
