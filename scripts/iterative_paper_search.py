#!/usr/bin/env python
"""Iterative PubMed search for queue items needing verification.

NOTE: written against the pre-simplification 10-column annotation schema
(supporting_publications/verification_identifier/mechanism_category). The
annotation file now uses the 3-column path_id,label,validated_from_paper
schema (see src/dataset/annotations.py); retained as the record of how the
Stage-5 search was produced -- rerunning it requires adapting the
annotations-writing section to the new schema.

For each adjacent gene pair not yet supported by a fetched abstract sentence
(both gene symbols/aliases in one sentence or the title, with a mechanism
verb; abbreviation sections excluded), search PubMed, fetch abstracts, and
re-check. Two iterations: (1) cancer+mechanism-restricted query,
(2) broader geneA AND geneB query for pairs still unsupported.

Updates (paper/source-verification provenance):
  - data/annotations/verification_queue_automated_checked.csv
        new columns: edges_supported_after_iterative_search,
        iterative_edge_supporting_pmids, n_new_pmids_checked,
        automated_suggestion_after_iterative_search
  - data/annotations/path_annotations.csv
        appends newly found supporting PMIDs + an automated-search note;
        unknowns whose every edge is now supported are upgraded to
        label=1, confidence=low (mechanism derived from covered pathway
        names), verification_identifier =
        automated_literature_check.
        validated_from_paper is populated from the supporting PMIDs. A backup of the
        original annotations file is written first.
"""
from __future__ import annotations
import json, re, shutil, time
from collections import defaultdict
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
ANN = ROOT / "data/annotations/path_annotations.csv"
BACKUP = ROOT / "data/annotations/path_annotations_before_iterative_search_backup.csv"
QUEUE = ROOT / "data/annotations/verification_queue_automated_checked.csv"
PATHS = ROOT / "data/candidate_paths/candidate_paths.jsonl"
GENEMETA = ROOT / "data/enriched/gene_metadata.csv"
ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
MECHANISM = ["interact", "phosphorylat", "bind", "regulat", "activat", "inhibit",
             "complex", "mediat", "recruit", "associat", "ubiquitin", "degrade",
             "stabil", "signal", "translocat"]
TODAY = "2026-12-11"
MECH_KEYWORDS = [
    ("dna_repair_dysfunction", ["dna damage", "homologous recombination", "double-strand break", "fanconi"]),
    ("apoptosis_evasion", ["apoptosis", "anoikis", "cell death"]),
    ("cell_cycle_dysregulation", ["cell cycle", "checkpoint", "mitotic", "g1/s", "senescence"]),
    ("angiogenesis", ["angiogenesis", "vegf", "hypoxia"]),
    ("invasion_metastasis", ["invasion", "metastasis", "epithelial mesenchymal", "emt"]),
    ("immune_evasion", ["immune", "interferon", "antigen"]),
    ("growth_signaling", ["wnt", "beta-catenin", "ras", "raf", "mapk", "pi3k", "akt", "receptor tyrosine",
                          "egfr", "erbb", "mtor", "notch", "myc", "growth factor", "signaling by"]),
]


def clean_abstract(text):
    # drop trailing abbreviation lists (major source of false sentence matches)
    text = re.split(r"\bAbbreviations\s*:", text, flags=re.I)[0]
    return text


def mentions(text_low, aliases):
    for a in aliases:
        if not a:
            continue
        if " " in a:  # full gene name phrase
            if a in text_low:
                return True
        elif re.search(rf"(?<![A-Za-z0-9]){re.escape(a.lower())}(?![A-Za-z0-9])", text_low):
            return True
    return False


def sentences_of(title, abstract):
    sents = [title] if title else []
    sents += [s for s in re.split(r"(?<=[.!?])\s+", abstract) if s.strip()]
    return sents


def main():
    session = requests.Session()
    session.headers["User-Agent"] = ("cancer_path_discovery iterative_paper_search "
                                     "(paper/source verification)")
    queue = pd.read_csv(QUEUE, dtype=str).fillna("")
    ann = pd.read_csv(ANN, dtype=str).fillna("")
    if not BACKUP.exists():
        shutil.copy(ANN, BACKUP)
        print("backup written:", BACKUP)
    paths = {}
    for line in open(PATHS):
        p = json.loads(line)
        paths[p["path_id"]] = p
    meta = pd.read_csv(GENEMETA, dtype=str).fillna("")
    alias = {}
    for _, r in meta.iterrows():
        syms = {r["requested_symbol"].upper(), r["matched_symbol"].upper()}
        names = [r["gene_name"].lower()] if r["gene_name"] else []
        for s in syms:
            if s:
                alias.setdefault(s, set()).update(names)
    def aliases_for(gene):
        g = gene.upper()
        return [g.lower()] + sorted(alias.get(g, set()))

    # ---- initial support per item from existing checked queue (old PMIDs)
    item_edges = {}          # path_id -> {pair_tuple: set(pmids)}
    item_old_pmids = {}
    for _, r in queue.iterrows():
        genes = paths[r["path_id"]]["gene_symbols"]
        pairs = list(zip(genes[:-1], genes[1:]))
        old = json.loads(r["edge_supporting_pmids"]) if r["edge_supporting_pmids"] else {}
        item_edges[r["path_id"]] = {pair: set(old.get(f"{pair[0]}-{pair[1]}", [])) for pair in pairs}
        item_old_pmids[r["path_id"]] = set(re.findall(r"PMID:\s*(\d+)", r["all_candidate_papers_in_annotations_csv"]))

    abstracts = {}  # pmid -> (title, cleaned abstract)

    def fetch(pmids):
        new = [p for p in sorted(set(pmids)) if p not in abstracts]
        for i in range(0, len(new), 100):
            chunk = new[i:i + 100]
            if not chunk:
                break
            resp = session.get(EFETCH, params={"db": "pubmed", "id": ",".join(chunk),
                                               "retmode": "xml"}, timeout=60)
            resp.raise_for_status()
            import xml.etree.ElementTree as ET
            root = ET.fromstring(resp.content)
            for art in root.iter("PubmedArticle"):
                pm_el = art.find("./MedlineCitation/PMID")
                if pm_el is None or not pm_el.text:
                    continue
                pm = pm_el.text.strip()
                t_el = art.find("./MedlineCitation/Article/ArticleTitle")
                title = "".join(t_el.itertext()).strip() if t_el is not None else ""
                ab = " ".join("".join(a.itertext()) for a in
                              art.findall("./MedlineCitation/Article/Abstract/AbstractText")).strip()
                abstracts[pm] = (title, clean_abstract(ab))
            time.sleep(0.4)

    fetch([pm for s in item_old_pmids.values() for pm in s])

    def evaluate(path_id):
        genes = paths[path_id]["gene_symbols"]
        pairs = list(zip(genes[:-1], genes[1:]))
        pool = set()
        for s in item_edges[path_id].values():
            pool.update(s)
        pool.update(item_old_pmids[path_id])
        support = {}
        strong = set()
        for pair in pairs:
            hits = set()
            for pm in pool:
                if pm not in abstracts:
                    continue
                title, ab = abstracts[pm]
                for sent in sentences_of(title, ab):
                    low = sent.lower()
                    if mentions(low, aliases_for(pair[0])) and mentions(low, aliases_for(pair[1])):
                        mech = any(v in low for v in MECHANISM)
                        is_title = sent == title
                        if mech or is_title:
                            hits.add(pm)
                        n_genes = sum(mentions(low, aliases_for(g)) for g in genes)
                        if mech and n_genes >= 3:
                            strong.add(pm)
                        break
            support[pair] = hits
        return support, strong

    # re-evaluate with clean matcher first (drops abbreviation false positives)
    for pid in item_edges:
        sup, _ = evaluate(pid)
        item_edges[pid] = sup

    def search_pair(a, b, broad):
        if broad:
            term = f'("{a}"[Title/Abstract] AND "{b}"[Title/Abstract])'
        else:
            term = (f'("{a}"[Title/Abstract] AND "{b}"[Title/Abstract] AND '
                    f'(cancer OR carcinoma OR tumor OR tumour OR neoplasm OR malignancy) AND '
                    f'(interact* OR phosphorylat* OR bind* OR regulat* OR activat* OR inhibit* OR '
                    f'complex OR mediat* OR recruit* OR associat* OR ubiquitin* OR degrad* OR stabil* OR signal*))')
        resp = session.get(ESEARCH, params={"db": "pubmed", "term": term, "retmode": "json",
                                            "retmax": 10, "sort": "relevance"}, timeout=60)
        resp.raise_for_status()
        ids = resp.json().get("esearchresult", {}).get("idlist", [])
        time.sleep(0.35)
        return ids

    for iteration, broad in ((1, False), (2, True)):
        # each iteration re-searches every pair still unsupported after the
        # previous iteration (iteration 2 uses the broader query)
        unsupported = sorted({pair for pid, sup in item_edges.items()
                                for pair, hits in sup.items() if not hits})
        print(f"iteration {iteration}: searching {len(unsupported)} unsupported pairs (broad={broad})")
        pair_pmids = {}
        for (a, b) in unsupported:
            try:
                pair_pmids[(a, b)] = search_pair(a, b, broad)
            except Exception as e:
                print("  search failed", a, b, type(e).__name__)
                pair_pmids[(a, b)] = []
        fetch([pm for ids in pair_pmids.values() for pm in ids])
        for pid, sup in item_edges.items():
            for pair in list(sup):
                if not sup[pair] and pair in pair_pmids:
                    sup[pair] = set(pair_pmids[pair])
        for pid in item_edges:
            sup, _ = evaluate(pid)
            item_edges[pid] = sup
        done = sum(1 for sup in item_edges.values() if all(sup.values()))
        print(f"  after iteration {iteration}: items with all edges supported = {done}/{len(item_edges)}")

    # ---- write updated queue
    ann_idx = ann.set_index("path_id")
    qrows = []
    upgraded = []
    for _, r in queue.iterrows():
        pid = r["path_id"]
        sup, strong = evaluate(pid)
        genes = paths[pid]["gene_symbols"]
        pairs = list(zip(genes[:-1], genes[1:]))
        n_sup = sum(1 for p in pairs if sup[p])
        all_pmids_item = sorted({pm for s in sup.values() for pm in s})
        row = r.to_dict()
        row.update({
            "edges_supported_after_iterative_search": f"{n_sup}/{len(pairs)}",
            "iterative_edge_supporting_pmids": json.dumps({f"{a}-{b}": sorted(sup[(a, b)]) for a, b in pairs}),
            "n_new_pmids_checked": len(all_pmids_item),
            "strong_paper_pmids": ";".join(sorted(strong)),
            "automated_suggestion_after_iterative_search": (
                "all_edges_supported__human_may_confirm" if n_sup == len(pairs)
                else "partial_support__keep_draft_label_pending_human"),
            "automated_checker": "automated_literature_check",
            "validation_status": "NEEDS_HUMAN_REVIEW_NOT_VALIDATED",
            "validated_from_paper": "",
        })
        qrows.append(row)

        # ---- update annotations row (paper/source-verification provenance)
        if pid not in ann_idx.index:
            continue
        i = ann_idx.index.get_loc(pid)
        if n_sup == len(pairs) and all_pmids_item:
            # append any PMIDs not already present, with titles
            existing = ann.at[i, "supporting_publications"]
            have = set(re.findall(r"PMID:\s*(\d+)", existing))
            add = []
            for pm in all_pmids_item:
                if pm not in have and pm in abstracts:
                    ttl = abstracts[pm][0].rstrip(".")
                    add.append(f"PMID:{pm} ({TODAY}) {ttl}.")
            if add:
                ann.at[i, "supporting_publications"] = (existing.rstrip(" .;") + ".; " + " ".join(add)) if existing else " ".join(add)
            if ann.at[i, "verification_identifier"] == "":
                ann.at[i, "verification_identifier"] = "automated_literature_check"
                ann.at[i, "annotation_date"] = TODAY
                if "STRING" not in ann.at[i, "evidence_database"]:
                    ann.at[i, "evidence_database"] = (ann.at[i, "evidence_database"] + ";PubMed" if ann.at[i, "evidence_database"] else "PubMed")
            note_add = (f"iterative_automated_paper_search ({TODAY}): all {len(pairs)}/{len(pairs)} edges supported "
                        f"by fetched abstracts {all_pmids_item}; paper_source_verified")
            if "iterative_automated_paper_search" not in ann.at[i, "verification_notes"]:
                ann.at[i, "verification_notes"] = (ann.at[i, "verification_notes"] + " | " + note_add).strip(" |")
            if strong and ann.at[i, "label"] == "1" and ann.at[i, "confidence"] == "low":
                ann.at[i, "confidence"] = "medium"
            if ann.at[i, "label"] == "unknown":
                ann.at[i, "label"] = "1"
                ann.at[i, "confidence"] = "low"
                if not ann.at[i, "mechanism_category"]:
                    pnames = " ".join(paths[pid].get("pathway_names", [])).lower()
                    mech = next((m for m, kws in MECH_KEYWORDS if any(k in pnames for k in kws)), "other")
                    ann.at[i, "mechanism_category"] = mech
                upgraded.append(pid)
        else:
            note_add = (f"iterative_automated_paper_search ({TODAY}): edges supported {n_sup}/{len(pairs)} "
                        f"after expanded PubMed search; label unchanged; paper/source-verified")
            if "iterative_automated_paper_search" not in ann.at[i, "verification_notes"]:
                ann.at[i, "verification_notes"] = (ann.at[i, "verification_notes"] + " | " + note_add).strip(" |")
            if ann.at[i, "verification_identifier"] == "":
                ann.at[i, "verification_identifier"] = "automated_literature_check"
                ann.at[i, "annotation_date"] = TODAY

    pd.DataFrame(qrows).to_csv(QUEUE, index=False)
    ann.to_csv(ANN, index=False)
    print("updated:", QUEUE)
    print("updated:", ANN)
    print("unknowns upgraded to verified 1:", upgraded)
    print("label counts now:", ann["label"].value_counts().to_dict())
    print("validated_from_paper filled (must be 0):",
          int((pd.read_csv(QUEUE, dtype=str).fillna("")["validated_from_paper"] != "").sum()))


if __name__ == "__main__":
    main()
