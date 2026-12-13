"""SYNTHETIC TEST FIXTURES ONLY. Gene names (SYN_*) are fake; nothing here is biological evidence."""
import json, random
from pathlib import Path
import pandas as pd
from src.enrichment import mygene, reactome, string_db

LABELED = [f"SYNL{i:02d}" for i in range(8)]
SEED_INTER = [f"SYNI{i:02d}" for i in range(4)]
NEW = [f"SYNN{i:02d}" for i in range(4)]
ALL = LABELED + SEED_INTER + NEW
TS = "2000-01-01T00:00:00+00:00"


def write_seed(path):
    rows = []
    for i, g in enumerate(LABELED):
        rows.append((g, "oncogene" if i % 2 == 0 else "tumor_suppressor", "synthetic_test", "synthetic", "true", "synthetic"))
    for g in SEED_INTER:
        rows.append((g, "unknown", "pathway_context_only", "not_applicable", "true", "synthetic"))
    pd.DataFrame(rows, columns=["gene_symbol", "cancer_role", "label_source", "label_confidence", "is_seed", "description"]).to_csv(path, index=False)


def string_rows(seed=0, p=0.4):
    rng = random.Random(seed); rows = []
    for i, a in enumerate(ALL):
        for b in ALL[i + 1:]:
            if rng.random() < p:
                s = rng.randint(700, 999) / 1000
                rows.append({"stringId_A": f"9606.{a}", "stringId_B": f"9606.{b}", "preferredName_A": a, "preferredName_B": b,
                             "ncbiTaxonId": "9606", "score": s, "nscore": 0, "fscore": 0, "pscore": 0, "ascore": 0,
                             "escore": round(rng.random(), 3), "dscore": round(rng.random(), 3), "tscore": round(rng.random(), 3)})
    return rows


def write_enriched(d, seed=0, physical=True):
    d = Path(d); d.mkdir(parents=True, exist_ok=True)
    recs, _ = string_db.parse_rows(string_rows(seed), "synthetic", "functional", TS)
    pd.DataFrame(string_db.dedupe(recs), columns=string_db.COLUMNS).to_csv(d / "string_interactions.csv", index=False)
    prec = [dict(r, network_type="physical") for r in recs[::5]] if physical else []
    pd.DataFrame(string_db.dedupe(prec), columns=string_db.COLUMNS).to_csv(d / "string_physical_interactions.csv", index=False)
    prot = string_db.proteins_table(recs, LABELED + SEED_INTER)
    pd.DataFrame(prot).to_csv(d / "proteins.csv", index=False)
    meta = [{"requested_symbol": g, "matched_symbol": g, "entrez_id": str(1000 + i), "ensembl_id": f"ENSG{i:011d}", "uniprot_id": "",
             "gene_name": f"synthetic gene {g}", "gene_type": "protein-coding", "summary": "", "organism": "Homo sapiens (9606)",
             "source": "synthetic", "query_used": "", "warnings": "", "retrieved_at": TS} for i, g in enumerate(ALL) if i % 5 != 4]
    pd.DataFrame(meta, columns=mygene.COLUMNS).to_csv(d / "gene_metadata.csv", index=False)
    rng = random.Random(seed + 1); rp = []
    for k in range(3):
        for g in ALL:
            if rng.random() < 0.5:
                rp.append({"gene_symbol": g, "entrez_id": "", "reactome_id": f"R-HSA-{9000 + k}", "pathway_name": f"synthetic pathway {k}",
                           "species": "Homo sapiens", "pathway_url": f"https://reactome.org/PathwayBrowser/#/R-HSA-{9000 + k}",
                           "source": "synthetic", "mapping_method": "synthetic", "retrieved_at": TS})
    pd.DataFrame(rp, columns=reactome.COLUMNS).to_csv(d / "reactome_pathways.csv", index=False)


class FakeResp:
    def __init__(self, status=200, payload=None, headers=None, bad_json=False):
        self.status_code, self._p, self.headers, self.bad = status, payload, headers or {}, bad_json
        self.text = json.dumps(payload) if payload is not None else ""

    def json(self):
        if self.bad:
            raise ValueError("bad json")
        return self._p


class FakeSession:
    """routes: list of (substring, handler(method,url,params,data)->FakeResp | Exception)."""
    def __init__(self, routes):
        self.routes, self.calls = routes, []

    def request(self, method, url, params=None, data=None, headers=None, timeout=None):
        self.calls.append((method, url, params, data))
        for sub, h in self.routes:
            if sub in url:
                r = h(method, url, params, data)
                if isinstance(r, Exception):
                    raise r
                return r
        return FakeResp(404, None)


def mygene_hit(sym, i=1):
    return {"symbol": sym, "name": f"{sym} name", "entrezgene": str(i), "ensembl": {"gene": f"ENSG{i:011d}"}, "type_of_gene": "protein-coding",
            "taxid": 9606, "_score": 10.0, "uniprot": {"Swiss-Prot": "P04637"}}
