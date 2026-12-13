"""STRING interaction retrieval and expansion.

Score semantics (documented): the STRING API returns scores as floats in [0,1];
the project stores the raw float (`combined_score`) AND an integer 0-1000 view
(`combined_score_1000`, the scale used for the 700 threshold). Scores are
confidence that an association is *functionally relevant*, not probabilities of
direct physical binding and not evidence of causality or direction.
Associations are undirected; no direction is ever assigned.
"""
from __future__ import annotations
from src.common import utc_now

API = "https://string-db.org/api/json"
CHANNELS = {"nscore": "neighborhood", "fscore": "fusion", "pscore": "cooccurrence",
            "ascore": "coexpression", "escore": "experimental", "dscore": "database",
            "tscore": "textmining"}
COLUMNS = (["gene_a", "gene_b", "string_id_a", "string_id_b", "ncbi_taxon_id", "combined_score",
            "combined_score_1000"] + [f"score_{v}" for v in CHANNELS.values()] +
           ["network_type", "source", "endpoint", "retrieved_at"])


def _f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def parse_rows(rows, endpoint: str, network_type: str = "functional", retrieved_at: str | None = None,
               species: int = 9606):
    """Return (records, rejects). Malformed rows are reported, not dropped silently."""
    retrieved_at = retrieved_at or utc_now()
    recs, rejects = [], []
    for r in rows if isinstance(rows, list) else []:
        a, b = r.get("preferredName_A"), r.get("preferredName_B")
        ia, ib = r.get("stringId_A"), r.get("stringId_B")
        s = _f(r.get("score"))
        if not (a and b and ia and ib):
            rejects.append({"reason": "missing_identifier", "row": r}); continue
        if s is None or not 0.0 <= s <= 1.0:
            rejects.append({"reason": "invalid_score", "row": r}); continue
        if str(r.get("ncbiTaxonId", species)) != str(species):
            rejects.append({"reason": "wrong_species", "row": r}); continue
        if a.upper() == b.upper():
            rejects.append({"reason": "self_loop", "row": r}); continue
        rec = {"gene_a": a, "gene_b": b, "string_id_a": ia, "string_id_b": ib,
               "ncbi_taxon_id": int(species), "combined_score": s,
               "combined_score_1000": int(round(s * 1000))}
        for k, name in CHANNELS.items():
            v = _f(r.get(k))
            rec[f"score_{name}"] = v if v is not None and 0 <= v <= 1 else None
        rec.update({"network_type": network_type, "source": "STRING", "endpoint": endpoint,
                    "retrieved_at": retrieved_at})
        recs.append(rec)
    return recs, rejects


def dedupe(records: list[dict]) -> list[dict]:
    """Deduplicate undirected pairs per network_type; keep highest combined score."""
    best: dict = {}
    for r in records:
        key = (r.get("network_type", "functional"), *sorted([r["string_id_a"], r["string_id_b"]]))
        if key not in best or r["combined_score"] > best[key]["combined_score"]:
            best[key] = r
    return sorted(best.values(), key=lambda r: (r["network_type"], r["gene_a"], r["gene_b"]))


def _batches(items, n):
    for i in range(0, len(items), n):
        yield items[i:i + n]


def fetch_partners(client, symbols, species=9606, min_score=700, limit=20, caller="cancer_path_discovery",
                   batch_size=10):
    """Return (records, rejects, failed_symbols, empty_symbols)."""
    recs, rej, failed, empty = [], [], [], []
    ep = f"{API}/interaction_partners"
    for batch in _batches(sorted(symbols), batch_size):
        res = client.request_json("POST", ep, data={"identifiers": "\r".join(batch), "species": species,
                                                    "required_score": int(min_score), "limit": limit,
                                                    "caller_identity": caller})
        if not res.ok:
            failed.extend(batch); continue
        rr, rj = parse_rows(res.data, ep, "functional", species=species)
        rej += rj
        if not rr:
            empty.extend(batch); client.stats.empty += 1
        recs += rr
    return recs, rej, failed, empty


def fetch_network(client, symbols, species=9606, min_score=700, network_type="functional",
                  caller="cancer_path_discovery"):
    """Interactions among a set of proteins (edges between expanded proteins)."""
    ep = f"{API}/network"
    res = client.request_json("POST", ep, data={"identifiers": "\r".join(sorted(symbols)), "species": species,
                                                "required_score": int(min_score), "network_type": network_type,
                                                "caller_identity": caller})
    if not res.ok:
        return [], [], False
    rr, rj = parse_rows(res.data, ep, network_type, species=species)
    if not rr:
        client.stats.empty += 1
    return rr, rj, True


def proteins_table(records, seed_symbols, rounds_map: dict | None = None) -> list[dict]:
    """One row per protein seen; distinguishes seeds from newly discovered proteins."""
    seeds = {s.upper() for s in seed_symbols}
    seen: dict = {}
    for r in records:
        for g, i in ((r["gene_a"], r["string_id_a"]), (r["gene_b"], r["string_id_b"])):
            seen.setdefault(g.upper(), {"gene_symbol": g, "string_id": i})
    for s in seeds:
        seen.setdefault(s, {"gene_symbol": s, "string_id": ""})
    rounds_map = rounds_map or {}
    rows = []
    for k, v in sorted(seen.items()):
        is_seed = k in seeds
        rows.append({**v, "is_seed": is_seed, "discovered_round": 0 if is_seed else rounds_map.get(k, 1),
                     "node_origin": "seed" if is_seed else "string_expansion"})
    return rows
