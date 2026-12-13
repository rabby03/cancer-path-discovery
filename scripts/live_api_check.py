#!/usr/bin/env python
"""Live connectivity check for MyGene.info, STRING and Reactome (needs internet)."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.enrichment.http import ApiClient
from src.enrichment import mygene, reactome, string_db


def check():
    res = {}
    c = ApiClient("live", max_retries=1, backoff=0.5)
    st, rec, _ = mygene.fetch_gene(c, "TP53"); res["MyGene.info"] = (st, rec and rec["entrez_id"])
    recs, rej, failed, empty = string_db.fetch_partners(c, ["TP53"], limit=3)
    res["STRING"] = ("success" if recs else ("failed" if failed else "empty"), len(recs))
    st, recs, d = reactome.fetch_pathways(c, "TP53", "7157", "P04637", "ENSG00000141510")
    res["Reactome"] = (st, len(recs))
    return res


if __name__ == "__main__":
    r = check()
    for k, v in r.items():
        print(f"{k:12s} {v}")
    sys.exit(0 if all(v[0] == "success" for v in r.values()) else 1)
