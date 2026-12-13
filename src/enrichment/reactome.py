"""Reactome pathway enrichment with multiple identifier-mapping routes.

Routes (tried in order, independent of MyGene when it failed):
  1. Content Service mapping by UniProt accession (if known)
  2. Content Service mapping by Ensembl gene ID (if known)
  3. Analysis Service projection by gene symbol (always available)
NOTE: endpoint behaviour was implemented from public documentation and verified
only against mocked responses in the build sandbox (no network). Run
`python scripts/live_api_check.py` on a networked machine to verify.
"""
from __future__ import annotations
import re
from src.common import utc_now

CONTENT = "https://reactome.org/ContentService/data/mapping/{resource}/{identifier}/pathways"
ANALYSIS = "https://reactome.org/AnalysisService/identifiers/projection"
STID_RE = re.compile(r"^R-HSA-\d+$")
COLUMNS = ["gene_symbol", "entrez_id", "reactome_id", "pathway_name", "species", "pathway_url",
           "source", "mapping_method", "retrieved_at"]


def _rec(symbol, entrez, stid, name, species, method, ts):
    return {"gene_symbol": symbol, "entrez_id": entrez, "reactome_id": stid, "pathway_name": name,
            "species": species, "pathway_url": f"https://reactome.org/PathwayBrowser/#/{stid}",
            "source": "Reactome", "mapping_method": method, "retrieved_at": ts}


def parse_content_response(symbol, entrez, data, method, ts=None):
    ts = ts or utc_now()
    out = []
    for p in data if isinstance(data, list) else []:
        stid = p.get("stId")
        sp = p.get("speciesName", "")
        if stid and STID_RE.match(stid) and sp == "Homo sapiens":
            out.append(_rec(symbol, entrez, stid, p.get("displayName", ""), sp, method, ts))
    return out


def parse_analysis_response(symbol, entrez, data, ts=None):
    ts = ts or utc_now()
    out = []
    for p in (data.get("pathways", []) if isinstance(data, dict) else []):
        stid = p.get("stId")
        sp = (p.get("species") or {}).get("name", "")
        if stid and STID_RE.match(stid) and sp == "Homo sapiens":
            out.append(_rec(symbol, entrez, stid, p.get("name", ""), sp, "analysis_service_symbol", ts))
    return out


def fetch_pathways(client, symbol, entrez="", uniprot="", ensembl=""):
    """Return (status, records, detail). status: success | empty | failed."""
    routes, any_fail, errors = [], False, []
    if uniprot:
        routes.append(("content_uniprot", CONTENT.format(resource="UniProt", identifier=uniprot)))
    if ensembl:
        routes.append(("content_ensembl", CONTENT.format(resource="ENSEMBL", identifier=ensembl)))
    for method, url in routes:
        res = client.request_json("GET", url, params={"species": 9606})
        if res.ok:
            recs = parse_content_response(symbol, entrez, res.data, method)
            if recs:
                return "success", recs, method
        elif res.status == 404:
            continue                      # identifier unknown to Reactome => empty, not failure
        else:
            any_fail = True; errors.append(f"{method}:{res.error}")
    res = client.request_json("POST", ANALYSIS, params={"pageSize": 500, "page": 1, "sortBy": "ENTITIES_PVALUE",
                                                        "order": "ASC", "resource": "TOTAL"},
                              data=symbol, headers={"Content-Type": "text/plain"})
    if res.ok:
        recs = parse_analysis_response(symbol, entrez, res.data)
        if recs:
            return "success", recs, "analysis_service_symbol"
    elif res.status == 404:
        pass
    else:
        any_fail = True; errors.append(f"analysis:{res.error}")
    return ("failed", [], ";".join(errors)) if any_fail else ("empty", [], "no_pathways_found")
