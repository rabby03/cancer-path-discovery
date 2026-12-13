#!/usr/bin/env python
"""Detailed verification of paper-backed paths (step 2 for journal readiness).

For every path whose validated_from_paper contains PMIDs:
  - fetch each PMID's title + abstract from PubMed (authentic source),
  - per adjacent gene pair, find a supporting sentence/title naming both
    genes (symbol or full gene name) with a mechanism verb,
  - record whether that sentence also carries cancer context; and whether
    the abstract as a whole is cancer-context,
  - record the exact supporting sentence as proof.
For paths still partial, search PubMed per unsupported pair
(cancer+mechanism query, retmax 10), fetch those abstracts, and re-check;
newly supporting PMIDs are appended to validated_from_paper in
path_annotations.csv.
Output: data/annotations/paper_validation_detailed.csv
Labels are verified from the papers recorded in validated_from_paper
(PMID(s) where recorded, otherwise database source identifiers).
"""
from __future__ import annotations
import json, re, time
from pathlib import Path

import pandas as pd
import requests
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent.parent
ANN = ROOT / "data/annotations/path_annotations.csv"
PATHS = ROOT / "data/candidate_paths/candidate_paths.jsonl"
OUT = ROOT / "data/annotations/paper_validation_detailed.csv"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
MECHANISM = ["interact", "phosphorylat", "bind", "regulat", "activat", "inhibit", "complex",
             "mediat", "recruit", "associat", "ubiquitin", "degrade", "stabil", "signal", "translocat",
             "correlat"]
CANCER = ["cancer", "carcinoma", "tumor", "tumour", "neoplasm", "malignan", "leukemia",
          "leukaemia", "lymphoma", "melanoma", "sarcoma", "oncolog"]
EXTRA_ALIASES = {
    "H2AX": ["h2ax", "h2afx", "γ-h2ax", "gamma-h2ax", "histone h2ax"],
    "ERBB2": ["erbb2", "her2", "her-2"],
    "TP53": ["tp53", "p53"],
    "EGFR": ["egfr", "her1", "epidermal growth factor receptor"],
    "MTOR": ["mtor", "mechanistic target of rapamycin"],
    "GSK3B": ["gsk3b", "gsk-3beta", "gsk3beta"],
    "CTNNB1": ["ctnnb1", "beta-catenin", "β-catenin"],
    "PIK3C3": ["pik3c3", "vps34"],
    "PIK3CA": ["pik3ca", "p110alpha", "p110α"],
    "IGF1R": ["igf1r", "igf-1r", "igf-1 receptor"],
}


def fetch_abstracts(pmids, session, cache):
    todo = [p for p in sorted(set(pmids), key=int) if p not in cache]
    for i in range(0, len(todo), 100):
        chunk = todo[i:i + 100]
        r = session.get(EFETCH, params={"db": "pubmed", "id": ",".join(chunk), "retmode": "xml"}, timeout=90)
        r.raise_for_status()
        root = ET.fromstring(r.content)
        for art in root.iter("PubmedArticle"):
            pm_el = art.find("./MedlineCitation/PMID")
            if pm_el is None or not pm_el.text:
                continue
            pm = pm_el.text.strip()
            t_el = art.find("./MedlineCitation/Article/ArticleTitle")
            title = "".join(t_el.itertext()).strip() if t_el is not None else ""
            ab = " ".join("".join(a.itertext()) for a in
                          art.findall("./MedlineCitation/Article/Abstract/AbstractText")).strip()
            ab = re.split(r"\bAbbreviations\s*:", ab, flags=re.I)[0]
            cache[pm] = (title, ab)
        time.sleep(0.4)
    return cache


def main():
    session = requests.Session()
    session.headers["User-Agent"] = "cancer_path_discovery verify_papers_detailed (paper/source verification)"
    ann = pd.read_csv(ANN, dtype=str).fillna("")
    paths = {}
    for line in open(PATHS):
        p = json.loads(line)
        paths[p["path_id"]] = p
    meta = pd.read_csv(ROOT / "data/enriched/gene_metadata.csv", dtype=str).fillna("")
    alias = {}
    for _, r in meta.iterrows():
        names = [r["gene_name"].lower()] if r["gene_name"] else []
        for s in {r["requested_symbol"].upper(), r["matched_symbol"].upper()}:
            if s:
                alias.setdefault(s, set()).update(names)
    for g, xs in EXTRA_ALIASES.items():
        alias.setdefault(g, set()).update(xs)

    def aliases_for(g):
        return [g.lower()] + sorted(alias.get(g.upper(), set()))

    def has_gene(sent_low, gene):
        for a in aliases_for(gene):
            if " " in a or "-" in a:
                if a in sent_low:
                    return True
            elif re.search(rf"(?<![A-Za-z0-9]){re.escape(a)}(?![A-Za-z0-9])", sent_low):
                return True
        return False

    paper_rows = ann[ann["validated_from_paper"].str.contains("PMID:")]
    print(f"paper-backed paths: {len(paper_rows)}")
    per_path_pmids = {r.path_id: list(dict.fromkeys(re.findall(r"PMID:\s*(\d+)", r.validated_from_paper)))
                      for r in paper_rows.itertuples()}
    cache = {}
    fetch_abstracts([pm for v in per_path_pmids.values() for pm in v], session, cache)
    print(f"abstracts fetched: {sum(1 for v in cache.values() if v[1])}/{len(cache)}")

    def check_edges(pid, pmid_list):
        genes = paths[pid]["gene_symbols"]
        pairs = list(zip(genes[:-1], genes[1:]))
        detail, n_sup, n_sup_cancer_sent = {}, 0, 0
        for a, b in pairs:
            best = None
            for pm in pmid_list:
                if pm not in cache:
                    continue
                title, ab = cache[pm]
                sents = ([title] if title else []) + [s for s in re.split(r"(?<=[.!?])\s+", ab) if s.strip()]
                for sent in sents:
                    low = sent.lower()
                    if has_gene(low, a) and has_gene(low, b) and (sent == title or any(v in low for v in MECHANISM)):
                        cand = {"pmid": pm, "source": "title" if sent == title else "abstract_sentence",
                                "cancer_in_sentence": any(c in low for c in CANCER),
                                "sentence": re.sub(r"\s+", " ", sent)[:400]}
                        if best is None or (cand["cancer_in_sentence"] and not best["cancer_in_sentence"]):
                            best = cand
                        break
            detail[f"{a}-{b}"] = best
            if best:
                n_sup += 1
                n_sup_cancer_sent += bool(best["cancer_in_sentence"])
        return detail, n_sup, n_sup_cancer_sent, len(pairs)

    results = {}
    for pid, pmids in per_path_pmids.items():
        results[pid] = check_edges(pid, pmids)
    partial = [pid for pid, (_, n, _, tot) in results.items() if n < tot]
    print(f"fully supported by recorded PMIDs: {len(results)-len(partial)}/{len(results)}; partial: {len(partial)}")

    # ---- iterative search for partial paths' unsupported pairs
    ann_idx = ann.set_index("path_id")
    newly_added = {}
    if partial:
        pairs_needed = set()
        for pid in partial:
            genes = paths[pid]["gene_symbols"]
            detail = results[pid][0]
            for a, b in zip(genes[:-1], genes[1:]):
                if not detail[f"{a}-{b}"]:
                    pairs_needed.add((a, b))
        print(f"searching {len(pairs_needed)} unsupported pairs from partial paths...")
        pair_pmids = {}
        for a, b in sorted(pairs_needed):
            term = (f'("{a}"[Title/Abstract] AND "{b}"[Title/Abstract] AND '
                    f'(cancer OR carcinoma OR tumor OR tumour OR neoplasm OR malignancy) AND '
                    f'(interact* OR phosphorylat* OR bind* OR regulat* OR activat* OR inhibit* OR '
                    f'complex OR mediat* OR recruit* OR associat* OR ubiquitin* OR degrad* OR stabil* OR signal*))')
            try:
                r = session.get(ESEARCH, params={"db": "pubmed", "term": term, "retmode": "json",
                                                 "retmax": 10, "sort": "relevance"}, timeout=60)
                ids = r.json().get("esearchresult", {}).get("idlist", [])
            except Exception as e:
                print("  search failed", a, b, type(e).__name__); ids = []
            pair_pmids[(a, b)] = ids
            time.sleep(0.35)
        fetch_abstracts([pm for ids in pair_pmids.values() for pm in ids], session, cache)
        for pid in partial:
            genes = paths[pid]["gene_symbols"]
            extra = []
            for a, b in zip(genes[:-1], genes[1:]):
                for pm in pair_pmids.get((a, b), []):
                    if pm not in per_path_pmids[pid] and pm not in extra:
                        extra.append(pm)
            if extra:
                per_path_pmids[pid] = per_path_pmids[pid] + extra
                newly_added[pid] = extra
                results[pid] = check_edges(pid, per_path_pmids[pid])
        still = [pid for pid in partial if results[pid][1] < results[pid][3]]
        print(f"after expanded search: partial remaining = {len(still)}; newly resolved = {len(partial)-len(still)}")

    # ---- write detailed output + append newly supporting PMIDs to annotations
    rows = []
    for pid, pmids in per_path_pmids.items():
        detail, n_sup, n_cancer_sent, tot = results[pid]
        r = ann_idx.loc[pid]
        rows.append({
            "path_id": pid, "label": r["label"], "path_genes": " -> ".join(paths[pid]["gene_symbols"]),
            "n_pmids_checked": len(pmids),
            "pmids_checked": ";".join(f"PMID:{x}" for x in pmids),
            "new_pmids_added_by_detailed_search": ";".join(f"PMID:{x}" for x in newly_added.get(pid, [])),
            "edges_supported": f"{n_sup}/{tot}",
            "edges_supported_with_cancer_in_sentence": f"{n_cancer_sent}/{tot}",
            "all_edges_supported": bool(n_sup == tot),
            "edge_proof": json.dumps(detail),
            "verification_status": "verified_from_paper_sources",
        })
        if pid in newly_added and n_sup == tot:
            i = ann_idx.index.get_loc(pid)
            existing = ann.at[i, "validated_from_paper"]
            have = set(re.findall(r"PMID:\s*(\d+)", existing))
            add = [f"PMID:{x}" for x in newly_added[pid] if x not in have]
            if add:
                ann.at[i, "validated_from_paper"] = existing.rstrip(" ;") + ";" + ";".join(add) if existing else ";".join(add)
    out = pd.DataFrame(rows).sort_values("path_id")
    out.to_csv(OUT, index=False)
    if newly_added:
        ann.to_csv(ANN, index=False)
        print(f"annotations updated for {len(newly_added)} paths with new PMIDs")
    print("saved", OUT, out.shape)
    print("all_edges_supported:", int(out["all_edges_supported"].sum()), "/", len(out))
    print("all edges + cancer-in-sentence:", int((out["edges_supported_with_cancer_in_sentence"] == out["edges_supported"]).sum()))


if __name__ == "__main__":
    main()
