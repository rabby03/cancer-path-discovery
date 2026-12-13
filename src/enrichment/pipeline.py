"""Enrichment orchestration: STRING expansion -> MyGene -> Reactome.
Each source runs independently; a failure in one never erases records from another
or previously saved valid records."""
from __future__ import annotations
import json
from pathlib import Path

import pandas as pd

from src.common import SOFTWARE_VERSION, software_versions, utc_now, write_json
from src.enrichment import mygene, reactome, string_db
from src.enrichment.http import ApiClient


def load_seed_genes(path) -> pd.DataFrame:
    df = pd.read_csv(path, dtype=str).fillna("")
    required = ["gene_symbol", "cancer_role", "label_source", "label_confidence", "is_seed", "description"]
    miss = [c for c in required if c not in df.columns]
    if miss:
        raise ValueError(f"seed file missing columns: {miss}")
    if df["gene_symbol"].duplicated().any():
        raise ValueError("duplicate gene symbols in seed file")
    return df


def compute_status(n_success: int, n_failed: int, n_empty: int) -> str:
    """success: no failed requests and >=1 record; partial_success: records AND failures;
    empty: all requests OK but no biological records; failed: failures and no records."""
    if n_success > 0 and n_failed == 0:
        return "success"
    if n_success > 0:
        return "partial_success"
    if n_failed > 0:
        return "failed"
    return "empty"


def _read(path: Path, cols) -> pd.DataFrame:
    if path.exists() and path.stat().st_size > 0:
        try:
            return pd.read_csv(path, dtype=str).fillna("")
        except pd.errors.EmptyDataError:
            pass
    return pd.DataFrame(columns=cols)


def _cache_load(path: Path) -> dict:
    if path.exists():
        try:
            return json.loads(path.read_text())
        except json.JSONDecodeError:
            return {}
    return {}


def _api_block(name, client: ApiClient, endpoints, params, n_req, n_ok, n_fail, n_empty, started, extra=None):
    d = client.stats.to_dict() if client else {}
    block = {"api": name, "endpoints": endpoints, "query_parameters": params,
             "n_requested_genes": n_req, "successful_records": n_ok, "failed_requests": n_fail,
             "empty_responses": n_empty, "status": compute_status(n_ok, n_fail, n_empty),
             "retry_count": d.get("retries", 0), "http_status_codes": d.get("status_codes", {}),
             "errors": d.get("errors", []), "started_at": started, "completed_at": utc_now()}
    block.update(extra or {})
    return block


def run_enrichment(cfg: dict, seed_csv, out_dir, cache_dir, sources=("string", "mygene", "reactome"),
                   session=None, sleep=None) -> dict:
    out_dir, cache_dir = Path(out_dir), Path(cache_dir)
    out_dir.mkdir(parents=True, exist_ok=True); cache_dir.mkdir(parents=True, exist_ok=True)
    ec = cfg["enrichment"]
    started = utc_now()
    seeds = load_seed_genes(seed_csv)
    seed_syms = list(seeds["gene_symbol"])
    warnings, apis = [], {}

    def mk(name):
        kw = dict(session=session, timeout=ec["http_timeout"], max_retries=ec["http_max_retries"],
                  backoff=ec["http_backoff_seconds"])
        if sleep is not None:
            kw["sleep"] = sleep
        return ApiClient(name, **kw)

    # ---------------- STRING ----------------
    f_path, p_path = out_dir / "string_interactions.csv", out_dir / "string_physical_interactions.csv"
    prot_path = out_dir / "proteins.csv"
    existing_f = _read(f_path, string_db.COLUMNS)
    existing_p = _read(p_path, string_db.COLUMNS)
    if "string" in sources:
        t0 = utc_now(); cl = mk("STRING")
        new_f, new_p, failed, empty, rounds_map = [], [], [], [], {}
        frontier, known = set(seed_syms), {s.upper() for s in seed_syms}
        try:
            for rnd in range(1, int(ec["string_rounds"]) + 1):
                recs, rej, fl, em = string_db.fetch_partners(
                    cl, sorted(frontier), ec["species"], ec["string_min_score"],
                    ec["string_max_partners"], ec["caller_identity"])
                failed += fl; empty += em; new_f += recs
                if rej:
                    warnings.append(f"STRING round {rnd}: {len(rej)} rows rejected ({sorted({r['reason'] for r in rej})})")
                nxt = set()
                for r in recs:
                    for g in (r["gene_a"], r["gene_b"]):
                        if g.upper() not in known:
                            known.add(g.upper()); rounds_map[g.upper()] = rnd; nxt.add(g)
                frontier = nxt
                if not frontier:
                    break
            if len(known) > 1:  # edges among all proteins (incl. between newly found proteins)
                for nt, bucket in (("functional", new_f),) + ((("physical", new_p),) if ec["string_fetch_physical"] else ()):
                    recs, rej, ok = string_db.fetch_network(cl, sorted(known), ec["species"],
                                                            ec["string_min_score"] if nt == "functional" else cfg.get("graph", {}).get("physical_min_score", 400),
                                                            nt, ec["caller_identity"])
                    bucket += recs
                    if not ok:
                        failed.append(f"network:{nt}")
        except Exception as e:  # never let one source kill the run
            failed.append(f"exception:{type(e).__name__}:{e}")
            warnings.append(f"STRING raised {type(e).__name__}: {e}")
        n_ok = len(new_f) + len(new_p)
        merged_f = string_db.dedupe([_coerce_string(r) for r in existing_f.to_dict("records")] + new_f)
        merged_p = string_db.dedupe([_coerce_string(r) for r in existing_p.to_dict("records")] + new_p)
        pd.DataFrame(merged_f, columns=string_db.COLUMNS).to_csv(f_path, index=False)
        pd.DataFrame(merged_p, columns=string_db.COLUMNS).to_csv(p_path, index=False)
        prot = string_db.proteins_table(merged_f + merged_p, seed_syms, rounds_map)
        pd.DataFrame(prot, columns=["gene_symbol", "string_id", "is_seed", "discovered_round", "node_origin"]).to_csv(prot_path, index=False)
        apis["STRING"] = _api_block(
            "STRING", cl, [f"{string_db.API}/interaction_partners", f"{string_db.API}/network"],
            {"species": ec["species"], "required_score": ec["string_min_score"], "limit": ec["string_max_partners"],
             "rounds": ec["string_rounds"], "scale": "API scores are floats 0-1; combined_score_1000 = round(1000*score)"},
            len(seed_syms), n_ok, len(failed), len(empty), t0,
            {"failed_items": failed[:100], "empty_items": empty[:100],
             "records_functional_total_after_merge": len(merged_f), "records_physical_total_after_merge": len(merged_p),
             "records_preserved_from_previous_runs": len(existing_f) + len(existing_p),
             "new_proteins_discovered": sum(1 for p in prot if not p["is_seed"])})
    else:
        apis["STRING"] = {"api": "STRING", "status": "skipped"}
    prot_df = _read(prot_path, ["gene_symbol"])
    all_syms = sorted(set(seed_syms) | set(prot_df["gene_symbol"]) if len(prot_df) else set(seed_syms))

    # ---------------- MyGene ----------------
    gm_path = out_dir / "gene_metadata.csv"
    existing_g = _read(gm_path, mygene.COLUMNS)
    cache = _cache_load(cache_dir / "mygene_cache.json")
    if "mygene" in sources:
        t0 = utc_now(); cl = mk("MyGene.info")
        rows, n_ok, n_fail, n_empty, failed, empty, from_cache = [], 0, 0, 0, [], [], 0
        try:
            for s in all_syms:
                if s in cache:
                    rows.append(cache[s]); n_ok += 1; from_cache += 1; continue
                try:
                    st, rec, why = mygene.fetch_gene(cl, s)
                except Exception as e:  # one malformed gene/response must not abort the source
                    n_fail += 1; failed.append(f"{s} ({type(e).__name__}: {e})"); continue
                if st == "success":
                    cache[s] = rec; rows.append(rec); n_ok += 1
                elif st == "empty":
                    n_empty += 1; empty.append(s)
                else:
                    n_fail += 1; failed.append(s)
        finally:
            (cache_dir / "mygene_cache.json").write_text(json.dumps(cache, indent=1))
        cl.stats.empty = n_empty
        got = {r["requested_symbol"] for r in rows}
        keep = existing_g[~existing_g["requested_symbol"].isin(got)].to_dict("records")
        pd.DataFrame(rows + keep, columns=mygene.COLUMNS).sort_values("requested_symbol").to_csv(gm_path, index=False)
        apis["MyGene.info"] = _api_block(
            "MyGene.info", cl, [mygene.ENDPOINT], {"species": 9606, "fields": mygene.FIELDS, "queries": ["symbol:<g>", "alias:<g> (fallback)"]},
            len(all_syms), n_ok, n_fail, n_empty, t0,
            {"failed_items": failed, "empty_items": empty, "records_from_cache": from_cache,
             "records_preserved_from_previous_runs": len(keep)})
    else:
        apis["MyGene.info"] = {"api": "MyGene.info", "status": "skipped"}
    gm = _read(gm_path, mygene.COLUMNS).set_index("requested_symbol") if gm_path.exists() else pd.DataFrame()

    # ---------------- Reactome ----------------
    rp_path = out_dir / "reactome_pathways.csv"
    existing_r = _read(rp_path, reactome.COLUMNS)
    rcache = _cache_load(cache_dir / "reactome_cache.json")
    if "reactome" in sources:
        t0 = utc_now(); cl = mk("Reactome")
        rows, n_ok, n_fail, n_empty, failed, empty, from_cache = [], 0, 0, 0, [], [], 0
        try:
            for s in all_syms:
                if s in rcache:
                    rows += rcache[s]; n_ok += 1; from_cache += 1; continue
                ids = gm.loc[s].to_dict() if len(gm) and s in gm.index else {}
                try:
                    st, recs, detail = reactome.fetch_pathways(cl, s, ids.get("entrez_id", ""), ids.get("uniprot_id", ""),
                                                               ids.get("ensembl_id", ""))
                except Exception as e:  # one malformed gene/response must not abort the source
                    n_fail += 1; failed.append({"gene": s, "detail": f"{type(e).__name__}: {e}"}); continue
                if st == "success":
                    rcache[s] = recs; rows += recs; n_ok += 1
                elif st == "empty":
                    n_empty += 1; empty.append(s)
                else:
                    n_fail += 1; failed.append({"gene": s, "detail": detail})
        finally:
            (cache_dir / "reactome_cache.json").write_text(json.dumps(rcache, indent=1))
        cl.stats.empty = n_empty
        got = {r["gene_symbol"] for r in rows}
        keep = existing_r[~existing_r["gene_symbol"].isin(got)].to_dict("records")
        allr = pd.DataFrame(rows + keep, columns=reactome.COLUMNS).drop_duplicates(["gene_symbol", "reactome_id"])
        allr.sort_values(["gene_symbol", "reactome_id"]).to_csv(rp_path, index=False)
        apis["Reactome"] = _api_block(
            "Reactome", cl, [reactome.CONTENT, reactome.ANALYSIS], {"species": 9606, "routes": "UniProt, ENSEMBL, symbol (analysis)"},
            len(all_syms), n_ok, n_fail, n_empty, t0,
            {"genes_with_pathways": n_ok, "unmapped_genes": empty, "failed_items": failed,
             "records_from_cache": from_cache, "records_preserved_from_previous_runs": len(keep),
             "note": "'empty' = API answered, gene has no pathway; 'failed' = request error (distinct)"})
    else:
        apis["Reactome"] = {"api": "Reactome", "status": "skipped"}

    for name, b in apis.items():
        if b["status"] in ("failed", "partial_success"):
            warnings.append(f"{name} status={b['status']}: results may be incomplete; this is NOT evidence of absence.")
    manifest = {"software_version": SOFTWARE_VERSION, "software_environment": software_versions(),
                "started_at": started, "completed_at": utc_now(), "configuration": cfg["enrichment"],
                "n_seed_genes": len(seed_syms), "n_total_genes_after_expansion": len(all_syms),
                "apis": apis, "warnings": warnings,
                "provenance": {"STRING": "https://string-db.org (CC BY 4.0)", "MyGene.info": "https://mygene.info",
                               "Reactome": "https://reactome.org (see LICENSES_AND_DATA_SOURCES.md)"},
                "interpretation_notes": ["STRING scores are association confidences, not probabilities of causality or physical binding.",
                                         "Reactome membership is pathway context, not a causal transition."]}
    write_json(out_dir / "enrichment_manifest.json", manifest)
    return manifest


def _coerce_string(r: dict) -> dict:
    r = dict(r)
    def _f(v):
        try:
            return float(v)
        except (TypeError, ValueError):
            return None
    for k in ("combined_score",) + tuple(f"score_{v}" for v in string_db.CHANNELS.values()):
        v = r.get(k)
        r[k] = None if v in ("", None) or (isinstance(v, float) and v != v) else _f(v)
    r["combined_score_1000"] = int(round(r["combined_score"] * 1000)) if r.get("combined_score") is not None else 0
    r["ncbi_taxon_id"] = int(r.get("ncbi_taxon_id") or 9606)
    return r
