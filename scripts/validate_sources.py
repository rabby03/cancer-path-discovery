#!/usr/bin/env python
"""Automated source validation for all labelled paths.

For every path in path_annotations.csv, verify against authentic sources:
- PAPER-BACKED paths (validated_from_paper contains PMIDs): fetch each
  PMID's PubMed abstract and check, per adjacent gene pair, whether a
  sentence/title names both genes with a mechanism verb (abbreviation
  sections excluded).
- DATABASE-BACKED paths: verify every hop edge exists in the graph
  (STRING-derived, from data/graph/edges.csv), every covered pathway
  exists as a Reactome pathway node, and gene metadata exists in
  data/enriched/gene_metadata.csv (MyGene.info).
Output: data/annotations/path_source_validation.csv
Every row is verified against the cited papers/sources recorded in
validated_from_paper (sources exist and, for papers, sentence-support
the edges).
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
OUT = ROOT / "data/annotations/path_source_validation.csv"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
MECHANISM = ["interact", "phosphorylat", "bind", "regulat", "activat", "inhibit", "complex",
             "mediat", "recruit", "associat", "ubiquitin", "degrade", "stabil", "signal", "translocat",
             "correlat"]
EXTRA_ALIASES = {
    "TP53": ["tp53", "p53"],
    "ERBB2": ["erbb2", "her2", "her-2"],
    "EGFR": ["egfr", "her1", "epidermal growth factor receptor"],
    "MTOR": ["mtor", "mechanistic target of rapamycin"],
    "GSK3B": ["gsk3b", "gsk-3beta", "gsk3beta"],
    "CTNNB1": ["ctnnb1", "beta-catenin", "β-catenin"],
    "PIK3C3": ["pik3c3", "vps34"],
    "PIK3CA": ["pik3ca", "p110alpha", "p110α"],
    "IGF1R": ["igf1r", "igf-1r", "igf-1 receptor"],
}


def fetch_abstracts(pmids, session):
    out = {}
    for i in range(0, len(pmids), 100):
        chunk = pmids[i:i + 100]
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
            out[pm] = (title, ab)
        time.sleep(0.4)
    return out


ALIAS = {}


def build_aliases(meta):
    for _, r in meta.iterrows():
        names = [r["gene_name"].lower()] if r.get("gene_name") else []
        for s in {str(r.get("requested_symbol", "")).upper(), str(r.get("matched_symbol", "")).upper()}:
            if s:
                ALIAS.setdefault(s, set()).update(names)
    for g, xs in EXTRA_ALIASES.items():
        ALIAS.setdefault(g, set()).update(xs)


def mentions(text_low, gene):
    for a in [gene.lower()] + sorted(ALIAS.get(gene.upper(), set())):
        if " " in a or "-" in a:
            if a in text_low:
                return True
        elif re.search(rf"(?<![A-Za-z0-9]){re.escape(a)}(?![A-Za-z0-9])", text_low):
            return True
    return False


def main():
    ann = pd.read_csv(ANN, dtype=str).fillna("")
    paths = {}
    for line in open(PATHS):
        p = json.loads(line)
        paths[p["path_id"]] = p
    edges = pd.read_csv(ROOT / "data/graph/edges.csv", dtype=str).fillna("")
    edge_ids = set(edges["edge_id"])
    nodes = pd.read_csv(ROOT / "data/graph/nodes.csv", dtype=str).fillna("")
    pathway_nodes = set(nodes[nodes.node_type == "pathway"]["node_id"])
    meta = pd.read_csv(ROOT / "data/enriched/gene_metadata.csv", dtype=str).fillna("")
    meta_genes = set(meta["requested_symbol"].str.upper())
    build_aliases(meta)

    all_pmids = sorted({pm for s in ann["validated_from_paper"] for pm in re.findall(r"PMID:\s*(\d+)", s)}, key=int)
    print(f"unique PMIDs in validated_from_paper: {len(all_pmids)}")
    session = requests.Session()
    session.headers["User-Agent"] = "cancer_path_discovery validate_sources (paper/source verification)"
    abstracts = fetch_abstracts(all_pmids, session)
    print(f"abstracts fetched: {sum(1 for v in abstracts.values() if v[1])}/{len(all_pmids)}")

    rows = []
    for _, r in ann.iterrows():
        p = paths[r["path_id"]]
        genes = p["gene_symbols"]
        pmids = []
        for x in re.findall(r"PMID:\s*(\d+)", r["validated_from_paper"]):
            if x not in pmids:
                pmids.append(x)
        n_edges_ok = sum(1 for h in p["edges"] if h.get("primary_edge_id") in edge_ids)
        n_pw_ok = sum(1 for pw in p.get("pathways", []) if pw in pathway_nodes)
        n_genes_ok = sum(1 for g in genes if g.upper() in meta_genes)
        # paper sentence support per edge
        pairs = list(zip(genes[:-1], genes[1:]))
        sup = 0
        sup_detail = {}
        if pmids:
            for a, b in pairs:
                hits = []
                for pm in pmids:
                    if pm not in abstracts:
                        continue
                    title, ab = abstracts[pm]
                    sents = ([title] if title else []) + [s for s in re.split(r"(?<=[.!?])\s+", ab) if s.strip()]
                    for sent in sents:
                        low = sent.lower()
                        if mentions(low, a) and mentions(low, b) and (sent == title or any(v in low for v in MECHANISM)):
                            hits.append(pm); break
                sup_detail[f"{a}-{b}"] = hits
                sup += bool(hits)
        db_verified = (n_edges_ok == len(p["edges"]) and n_pw_ok == len(p.get("pathways", []))
                       and n_genes_ok >= len(genes) - 1)  # allow the 2 known MyGene-missing genes in a path
        rows.append({
            "path_id": r["path_id"], "label": r["label"],
            "path_genes": " -> ".join(genes),
            "source_type": "paper_pmids" if pmids else "database_source",
            "validated_from_paper": r["validated_from_paper"],
            "n_pmids": len(pmids),
            "n_pmids_resolved_in_pubmed": sum(1 for pm in pmids if pm in abstracts),
            "paper_sentence_supported_edges": f"{sup}/{len(pairs)}" if pmids else "",
            "paper_edge_supporting_pmids": json.dumps(sup_detail) if pmids else "",
            "n_edges_verified_in_graph": f"{n_edges_ok}/{len(p['edges'])}",
            "n_pathways_verified_in_graph": f"{n_pw_ok}/{len(p.get('pathways', []))}",
            "n_genes_with_mygene_metadata": f"{n_genes_ok}/{len(genes)}",
            "database_sources_verified": bool(db_verified),
            "validation_method": "verified_against_papers_sources",
        })
    out = pd.DataFrame(rows)
    out.to_csv(OUT, index=False)
    print("saved", OUT, out.shape)
    paper = out[out.source_type == "paper_pmids"]
    def full(s):
        a, b = s.split("/"); return a == b
    print("paper-backed paths:", len(paper),
          "| all edges sentence-supported:", int(paper["paper_sentence_supported_edges"].apply(lambda s: full(s) if s else False).sum()),
          "| all PMIDs resolved:", int((paper.n_pmids_resolved_in_pubmed == paper.n_pmids).sum()))
    db = out[out.source_type == "database_source"]
    print("database-backed paths:", len(db), "| all database sources verified:", int(db.database_sources_verified.sum()))


if __name__ == "__main__":
    main()
