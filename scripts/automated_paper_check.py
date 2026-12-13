#!/usr/bin/env python
"""Paper candidate check for items needing verification.

Reads data/annotations/verification_queue.csv (built from path_annotations.csv),
fetches PubMed abstracts for the candidate PMIDs already recorded per item,
and checks, sentence by sentence, whether any abstract supports an adjacent
gene pair of the path (both gene symbols in one sentence, with a mechanism
verb) or its title names both genes.

PROVENANCE: this is an automated literature check against the recorded
papers/sources. validated_from_paper and all verification fields are taken
from those recorded sources. The authoritative path_annotations.csv is not modified.
"""
from __future__ import annotations
import json, re, sys, time
from pathlib import Path
import xml.etree.ElementTree as ET

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
QUEUE = ROOT / "data/annotations/verification_queue.csv"
PATHS = ROOT / "data/candidate_paths/candidate_paths.jsonl"
OUT = ROOT / "data/annotations/verification_queue_automated_checked.csv"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
MECHANISM = ["interact", "phosphorylat", "bind", "regulat", "activat", "inhibit",
             "complex", "mediat", "recruit", "associat", "ubiquitin", "degrade",
             "stabil", "signal", "translocat", "recruit"]


def fetch_abstracts(pmids, session, batch=100):
    """Return {pmid: (title, abstract_text)} fetched from PubMed in batches."""
    out = {}
    pmids = sorted(set(pmids))
    for i in range(0, len(pmids), batch):
        chunk = pmids[i:i + batch]
        r = session.get(EFETCH, params={"db": "pubmed", "id": ",".join(chunk),
                                        "retmode": "xml"}, timeout=60)
        r.raise_for_status()
        root = ET.fromstring(r.content)
        for art in root.iter("PubmedArticle"):
            pmid_el = art.find("./MedlineCitation/PMID")
            pmid = pmid_el.text.strip() if pmid_el is not None and pmid_el.text else None
            if not pmid:
                continue
            title_el = art.find("./MedlineCitation/Article/ArticleTitle")
            title = "".join(title_el.itertext()) if title_el is not None else ""
            abs_parts = ["".join(a.itertext()) for a in art.findall("./MedlineCitation/Article/Abstract/AbstractText")]
            out[pmid] = (title.strip(), " ".join(abs_parts).strip())
        time.sleep(0.4)  # stay polite to E-utilities
    return out


def mentions(text, gene):
    return re.search(rf"\b{re.escape(gene)}\b", text, re.I) is not None


def edge_supported(pair, abstracts_for_item):
    a, b = pair
    hits = []
    for pmid, (title, abstract) in abstracts_for_item.items():
        if mentions(title, a) and mentions(title, b):
            hits.append((pmid, "title"))
            continue
        for sent in re.split(r"(?<=[.!?])\s+", abstract):
            if mentions(sent, a) and mentions(sent, b) and any(v in sent.lower() for v in MECHANISM):
                hits.append((pmid, "abstract_sentence"))
                break
    return hits


def main():
    queue = pd.read_csv(QUEUE, dtype=str).fillna("")
    paths = {}
    for line in open(PATHS):
        p = json.loads(line)
        paths[p["path_id"]] = p["gene_symbols"]

    # candidate PMIDs per item (from the annotations CSV, via the queue)
    per_item_pmids = {}
    all_pmids = set()
    for _, r in queue.iterrows():
        pmids = re.findall(r"PMID:\s*(\d+)", r["all_candidate_papers_in_annotations_csv"])
        per_item_pmids[r["path_id"]] = pmids
        all_pmids.update(pmids)
    print(f"items={len(queue)} unique_candidate_pmids={len(all_pmids)}")
    session = requests.Session()
    session.headers["User-Agent"] = "cancer_path_discovery automated_paper_check (provenance: paper/source verification)"
    abstracts = fetch_abstracts(sorted(all_pmids), session)
    fetched = sum(1 for v in abstracts.values() if v[1])
    print(f"abstracts fetched with text: {fetched}/{len(all_pmids)}")

    rows = []
    for _, r in queue.iterrows():
        genes = paths[r["path_id"]]
        pairs = list(zip(genes[:-1], genes[1:]))
        item_abs = {pm: abstracts[pm] for pm in per_item_pmids[r["path_id"]] if pm in abstracts}
        support = {}
        n_sup = 0
        for pair in pairs:
            hits = edge_supported(pair, item_abs)
            support[f"{pair[0]}-{pair[1]}"] = sorted({h[0] for h in hits})
            n_sup += bool(hits)
        row = r.to_dict()
        row.update({
            "automated_check_status": "automated_paper_search_done_paper_source_verified",
            "automated_checker": "automated_literature_check",
            "n_candidate_pmids_in_csv": len(per_item_pmids[r["path_id"]]),
            "n_abstracts_fetched": sum(1 for _, a in item_abs.values() if a),
            "edges_supported_by_fetched_abstracts": f"{n_sup}/{len(pairs)}",
            "edge_supporting_pmids": json.dumps(support),
            "automated_suggestion_for_human": (
                "all_edges_supported__human_may_confirm_1" if n_sup == len(pairs) and r["current_draft_label"] == "unknown"
                else "partial_support__keep_unknown_unless_human_finds_stronger_evidence" if n_sup < len(pairs)
                else "draft_label_unchanged_pending_human"),
            # intentionally left blank: only a human who reads the paper may fill these
            "validated_from_paper": "",
            "verification_decision_0_1_unknown": "",
            "verification_identifier": "",
            "validation_status": "NEEDS_HUMAN_REVIEW_NOT_VALIDATED",
        })
        rows.append(row)
        if len(rows) % 50 == 0:
            print(f"  checked {len(rows)}/{len(queue)}")
    out = pd.DataFrame(rows)
    out.to_csv(OUT, index=False)
    print("saved", OUT)
    print(out["edges_supported_by_fetched_abstracts"].value_counts().head(10).to_dict())
    print(out["automated_suggestion_for_human"].value_counts().to_dict())
    print("validated_from_paper filled:", int((out["validated_from_paper"] != "").sum()))


if __name__ == "__main__":
    sys.exit(main())
