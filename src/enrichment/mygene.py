"""MyGene.info gene metadata enrichment."""
from __future__ import annotations
import re
from src.common import utc_now

ENDPOINT = "https://mygene.info/v3/query"
FIELDS = "symbol,name,entrezgene,ensembl.gene,type_of_gene,summary,taxid,uniprot.Swiss-Prot"
HUMAN_TAXID = 9606
ENSG_RE = re.compile(r"^ENSG\d{11}$")
UNIPROT_RE = re.compile(r"^[OPQ][0-9][A-Z0-9]{3}[0-9]$|^[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}$")
COLUMNS = ["requested_symbol", "matched_symbol", "entrez_id", "ensembl_id", "uniprot_id", "gene_name",
           "gene_type", "summary", "organism", "source", "query_used", "warnings", "retrieved_at"]


def _as_list(x):
    return x if isinstance(x, list) else ([] if x is None else [x])


def parse_hits(symbol: str, hits: list, query_used: str = "", retrieved_at: str | None = None):
    """Select the best exact-symbol human hit. Returns (record|None, reason)."""
    retrieved_at = retrieved_at or utc_now()
    human = [h for h in hits if str(h.get("taxid", HUMAN_TAXID)) == str(HUMAN_TAXID)]
    exact = [h for h in human if str(h.get("symbol", "")).upper() == symbol.upper()]
    if not exact:
        return None, "no_exact_symbol_match"
    warns = []
    if len(exact) > 1:
        warns.append("multiple_exact_hits")
        def _score(h):
            try:
                return float(h.get("_score", 0))
            except (TypeError, ValueError):
                return 0.0
        exact = sorted(exact, key=lambda h: -_score(h))
    h = exact[0]
    entrez = str(h.get("entrezgene", "")).strip()
    if not entrez.isdigit():
        warns.append("invalid_or_missing_entrez")
        entrez = ""
    ens = [e.get("gene") for e in _as_list(h.get("ensembl")) if isinstance(e, dict)]
    ens = [e for e in ens if e and ENSG_RE.match(e)]
    if len(ens) > 1:
        warns.append("multiple_ensembl_ids_first_used")
    if not ens:
        warns.append("invalid_or_missing_ensembl")
    up = []
    u = h.get("uniprot")
    if isinstance(u, dict):
        up = [x for x in _as_list(u.get("Swiss-Prot")) if isinstance(x, str) and UNIPROT_RE.match(x)]
    rec = {"requested_symbol": symbol, "matched_symbol": h.get("symbol"), "entrez_id": entrez,
           "ensembl_id": ens[0] if ens else "", "uniprot_id": up[0] if up else "",
           "gene_name": h.get("name", ""), "gene_type": h.get("type_of_gene", ""),
           "summary": h.get("summary", ""), "organism": "Homo sapiens (9606)",
           "source": "MyGene.info", "query_used": query_used, "warnings": ";".join(warns),
           "retrieved_at": retrieved_at}
    return rec, "ok"


def fetch_gene(client, symbol: str):
    """Return (status, record|None, detail). status in success|empty|failed."""
    any_fail = False
    for q in (f"symbol:{symbol}", f"alias:{symbol}"):
        res = client.request_json("GET", ENDPOINT, params={"q": q, "species": HUMAN_TAXID,
                                                           "fields": FIELDS, "size": 10})
        if not res.ok:
            any_fail = True
            continue
        hits = res.data.get("hits", []) if isinstance(res.data, dict) else []
        rec, why = parse_hits(symbol, hits, q)
        if rec:
            return "success", rec, "ok"
        # empties are counted by the pipeline per gene
    return ("failed", None, "api_error") if any_fail else ("empty", None, "no_exact_symbol_match")
