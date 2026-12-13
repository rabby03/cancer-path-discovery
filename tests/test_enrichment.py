import json
import pandas as pd
import pytest
import requests
from src.common import load_config
from src.enrichment import mygene, reactome, string_db
from src.enrichment.http import ApiClient
from src.enrichment.pipeline import compute_status, run_enrichment
from synth import FakeResp, FakeSession, mygene_hit, write_seed, LABELED, SEED_INTER


def test_mygene_parsing_exact_match_and_ids():
    hits = [{"symbol": "TP53BP1", "entrezgene": "7158", "taxid": 9606}, mygene_hit("TP53", 7157)]
    rec, why = mygene.parse_hits("TP53", hits)
    assert rec["matched_symbol"] == "TP53" and rec["entrez_id"] == "7157" and rec["ensembl_id"].startswith("ENSG")
    assert rec["uniprot_id"] == "P04637" and rec["organism"].startswith("Homo sapiens")


def test_mygene_rejects_non_exact_and_invalid_ids_and_multiple_hits():
    assert mygene.parse_hits("TP53", [{"symbol": "TP53BP1", "taxid": 9606}])[0] is None
    assert mygene.parse_hits("TP53", [mygene_hit("TP53", 1) | {"taxid": 10090}])[0] is None
    bad = mygene_hit("X1") | {"entrezgene": "abc", "ensembl": {"gene": "bogus"}}
    rec, _ = mygene.parse_hits("X1", [bad])
    assert rec["entrez_id"] == "" and rec["ensembl_id"] == "" and "invalid_or_missing_entrez" in rec["warnings"]
    rec, _ = mygene.parse_hits("X1", [mygene_hit("X1", 1) | {"_score": 1}, mygene_hit("X1", 2) | {"_score": 5}])
    assert rec["entrez_id"] == "2" and "multiple_exact_hits" in rec["warnings"]


def test_reactome_parsing_filters_species_and_ids():
    data = [{"stId": "R-HSA-1", "displayName": "P1", "speciesName": "Homo sapiens"},
            {"stId": "R-MMU-2", "displayName": "mouse", "speciesName": "Mus musculus"},
            {"stId": "bad", "displayName": "x", "speciesName": "Homo sapiens"}]
    r = reactome.parse_content_response("G", "1", data, "m")
    assert [x["reactome_id"] for x in r] == ["R-HSA-1"] and r[0]["pathway_url"].endswith("R-HSA-1")
    a = reactome.parse_analysis_response("G", "", {"pathways": [{"stId": "R-HSA-5", "name": "N", "species": {"name": "Homo sapiens"}}]})
    assert a[0]["mapping_method"] == "analysis_service_symbol"


def test_reactome_works_without_mygene_ids_and_distinguishes_empty_from_failure():
    ok = FakeSession([("AnalysisService", lambda *a: FakeResp(200, {"pathways": [{"stId": "R-HSA-5", "name": "N", "species": {"name": "Homo sapiens"}}]}))])
    st, recs, d = reactome.fetch_pathways(ApiClient("r", session=ok, sleep=lambda s: None), "GENE")
    assert st == "success" and len(recs) == 1
    empty = FakeSession([("AnalysisService", lambda *a: FakeResp(404, None))])
    assert reactome.fetch_pathways(ApiClient("r", session=empty, sleep=lambda s: None), "GENE")[0] == "empty"
    fail = FakeSession([("AnalysisService", lambda *a: FakeResp(500, None))])
    assert reactome.fetch_pathways(ApiClient("r", session=fail, max_retries=1, sleep=lambda s: None), "GENE")[0] == "failed"


def test_string_parsing_scales_rejects_and_dedupe():
    rows = [{"stringId_A": "a", "stringId_B": "b", "preferredName_A": "A", "preferredName_B": "B", "ncbiTaxonId": 9606, "score": 0.873, "escore": 0.5},
            {"stringId_A": "b", "stringId_B": "a", "preferredName_A": "B", "preferredName_B": "A", "ncbiTaxonId": 9606, "score": 0.9},
            {"stringId_A": "a", "stringId_B": "a", "preferredName_A": "A", "preferredName_B": "A", "ncbiTaxonId": 9606, "score": 0.9},
            {"stringId_A": "a", "stringId_B": "c", "preferredName_A": "A", "preferredName_B": "C", "ncbiTaxonId": 9606, "score": 1.7}]
    recs, rej = string_db.parse_rows(rows, "ep")
    assert len(recs) == 2 and {r["reason"] for r in rej} == {"self_loop", "invalid_score"}
    assert recs[0]["combined_score_1000"] == 873 and recs[0]["score_experimental"] == 0.5 and recs[0]["score_textmining"] is None
    d = string_db.dedupe(recs)
    assert len(d) == 1 and d[0]["combined_score"] == 0.9


def test_retry_exponential_backoff_and_timeout():
    sleeps, calls = [], {"n": 0}
    def h(*a):
        calls["n"] += 1
        return requests.Timeout("t") if calls["n"] < 3 else FakeResp(200, {"ok": 1})
    c = ApiClient("x", session=FakeSession([("u", h)]), backoff=1.0, sleep=sleeps.append)
    r = c.request_json("GET", "http://u")
    assert r.ok and sleeps == [1.0, 2.0] and c.stats.retries == 2 and c.stats.successes == 1


def test_rate_limit_invalid_json_and_failure_reporting():
    sleeps = []
    seq = [FakeResp(429, None, {"Retry-After": "3"}), FakeResp(200, None, bad_json=True), FakeResp(200, {"a": 1})]
    c = ApiClient("x", session=FakeSession([("u", lambda *a: seq.pop(0))]), sleep=sleeps.append)
    assert c.request_json("GET", "http://u").ok and sleeps[0] == 3.0
    c2 = ApiClient("x", session=FakeSession([("u", lambda *a: FakeResp(500, None))]), max_retries=2, sleep=lambda s: None)
    r = c2.request_json("GET", "http://u")
    assert not r.ok and c2.stats.failures == 1 and c2.stats.status_codes[500] == 3
    assert c2.stats.errors[0]["error"] == "http_500"


def test_compute_status_values():
    assert compute_status(5, 0, 1) == "success" and compute_status(5, 1, 0) == "partial_success"
    assert compute_status(0, 2, 0) == "failed" and compute_status(0, 0, 3) == "empty"


def _routes(string_rows, reactome_ok=True, mygene_ok=True, counter=None):
    def partners(m, u, p, d):
        return FakeResp(200, string_rows)
    def net(m, u, p, d):
        return FakeResp(200, string_rows)
    def mg(m, u, p, d):
        if counter is not None: counter["mg"] += 1
        q = p["q"].split(":")[1]
        return FakeResp(200, {"hits": [mygene_hit(q, 5)]}) if mygene_ok else FakeResp(503, None)
    def rc(m, u, p, d):
        return FakeResp(200, {"pathways": [{"stId": "R-HSA-77", "name": "P", "species": {"name": "Homo sapiens"}}]}) if reactome_ok else FakeResp(500, None)
    return [("interaction_partners", partners), ("api/json/network", net), ("mygene.info", mg), ("reactome.org", rc)]


def _cfg():
    cfg = load_config(); cfg["enrichment"].update(http_max_retries=1, string_rounds=1, string_fetch_physical=False); return cfg


def test_expansion_marks_new_proteins_and_manifest(tmp_path):
    write_seed(tmp_path / "seed.csv")
    rows = [{"stringId_A": "9606.SYNL00", "stringId_B": "9606.NEWX", "preferredName_A": "SYNL00", "preferredName_B": "NEWX",
             "ncbiTaxonId": "9606", "score": 0.9, "escore": 0.8}]
    m = run_enrichment(_cfg(), tmp_path / "seed.csv", tmp_path / "out", tmp_path / "cache", session=FakeSession(_routes(rows)), sleep=lambda s: None)
    prot = pd.read_csv(tmp_path / "out" / "proteins.csv")
    assert prot.set_index("gene_symbol").loc["NEWX", "is_seed"] == False and prot.set_index("gene_symbol").loc["SYNL00", "is_seed"] == True
    assert m["apis"]["STRING"]["new_proteins_discovered"] == 1 and m["apis"]["STRING"]["status"] == "success"
    assert (tmp_path / "out" / "enrichment_manifest.json").exists()
    assert m["n_total_genes_after_expansion"] == len(LABELED) + len(SEED_INTER) + 1


def test_failed_source_does_not_destroy_other_sources_and_is_reported(tmp_path):
    write_seed(tmp_path / "seed.csv")
    rows = [{"stringId_A": "a", "stringId_B": "b", "preferredName_A": "SYNL00", "preferredName_B": "SYNL01", "ncbiTaxonId": "9606", "score": 0.9}]
    m = run_enrichment(_cfg(), tmp_path / "seed.csv", tmp_path / "out", tmp_path / "cache",
                       session=FakeSession(_routes(rows, reactome_ok=False)), sleep=lambda s: None)
    assert m["apis"]["Reactome"]["status"] == "failed" and m["apis"]["Reactome"]["failed_requests"] > 0
    assert m["apis"]["STRING"]["status"] == "success" and m["apis"]["MyGene.info"]["status"] == "success"
    assert len(pd.read_csv(tmp_path / "out" / "string_interactions.csv")) == 1
    assert any("Reactome" in w for w in m["warnings"])


def test_cache_and_preservation_of_previous_valid_records(tmp_path):
    write_seed(tmp_path / "seed.csv"); cnt = {"mg": 0}
    rows = [{"stringId_A": "a", "stringId_B": "b", "preferredName_A": "SYNL00", "preferredName_B": "SYNL01", "ncbiTaxonId": "9606", "score": 0.9}]
    run_enrichment(_cfg(), tmp_path / "seed.csv", tmp_path / "out", tmp_path / "cache", session=FakeSession(_routes(rows, counter=cnt)), sleep=lambda s: None)
    n1 = cnt["mg"]; assert n1 > 0
    # second run: everything fails, but cache + previous files must keep data
    dead = FakeSession([("", lambda *a: FakeResp(500, None))])
    m = run_enrichment(_cfg(), tmp_path / "seed.csv", tmp_path / "out", tmp_path / "cache", session=dead, sleep=lambda s: None)
    assert m["apis"]["MyGene.info"]["records_from_cache"] == len(LABELED) + len(SEED_INTER)
    assert m["apis"]["STRING"]["status"] == "failed"
    assert len(pd.read_csv(tmp_path / "out" / "string_interactions.csv")) == 1          # previous record preserved
    assert m["apis"]["STRING"]["records_preserved_from_previous_runs"] == 1
    assert len(pd.read_csv(tmp_path / "out" / "gene_metadata.csv")) == len(LABELED) + len(SEED_INTER)
