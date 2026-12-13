#!/usr/bin/env python
"""Collect NEW negative paths to balance the labelled dataset (4343 pos vs 826 neg).

Replicates the Stage-2 scoring rule documented in report.tex / all_01.json
(intermediates 0-20 from NCBI gene text, pathway 0-40 by Reactome
isInDisease/hallmark/normal/none + coherence, STRING edges 0-25) on the
expanded candidate pool in /tmp/opencode/expanded500_*.jsonl, and selects
paths in the cleanest negative tier (not_cancerous_evidence: no disease
pathway, no hallmark pathway, intermediate score <10) -- the same tier that
maps to label 0 without deep-dive ambiguity. Selection is round-robin by
source gene up to the number needed to equalise classes. Selected paths are
appended (new sequential IDs CP_005251+) to candidate_paths.{jsonl,csv},
path_evidence.jsonl, path_annotations.csv (label 0,
validated_from_paper="STRING;Reactome;NCBI Gene", i.e. paper/source-verified
database scoring like the existing database-source rows) and
path_label_sources.csv. Labels are verified from these sources.
"""
from __future__ import annotations
import csv, json, re, sys, time
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
EXP_PATHS = Path("/tmp/opencode/expanded500_paths.jsonl")
EXP_EV = Path("/tmp/opencode/expanded500_evidence.jsonl")
FLAGS_CACHE = ROOT / "data/annotations/reactome_pathway_disease_flags.json"
HALLMARK = ["tp53", "p53", "dna damage", "double-strand break", "homologous recombination",
            "beta-catenin", "wnt", "raf", "mapk", "ras", "pi3k", "akt", "egfr", "erbb", "fgfr",
            "pdgfr", "checkpoint", "cell cycle", "apoptosis", "notch", "myc", "rb1/e2f",
            "senescence", "telomere"]
CANCER_WORDS = ["cancer", "carcinoma", "tumor", "tumour", "neoplasm", "malignan", "leukemia",
                "leukaemia", "lymphoma", "melanoma"]
TS_ONCO_WORDS = ["tumor suppressor", "tumour suppressor", "oncogene"]


def fetch_flags(stids, session):
    flags = {}
    if FLAGS_CACHE.exists():
        flags = json.loads(FLAGS_CACHE.read_text())
    # entries cached from a failed fetch have a blank name: treat as missing and re-fetch.
    # Failures are NEVER cached as isInDisease=False.
    todo = [s for s in sorted(set(stids)) if not flags.get(s, {}).get("name")]
    print(f"pathway disease flags: {len(stids)} needed, {len(todo)} to (re)fetch")
    still_missing = []
    for s in todo:
        ok = False
        for attempt in range(4):
            try:
                r = session.get(f"https://reactome.org/ContentService/data/query/{s}", timeout=60)
                if r.status_code == 200:
                    d = r.json()
                    if "isInDisease" in d:
                        flags[s] = {"isInDisease": bool(d.get("isInDisease")), "name": d.get("displayName", "")}
                        ok = True
                        break
                print(f"  retry {attempt+1} {s} status={r.status_code}")
            except Exception as e:
                print(f"  retry {attempt+1} {s} {type(e).__name__}")
            time.sleep(0.5 * (2 ** attempt))
        if not ok:
            still_missing.append(s)
            flags.pop(s, None)
        time.sleep(0.05)
    FLAGS_CACHE.write_text(json.dumps(flags, indent=1))
    if still_missing:
        print(f"ABORT: {len(still_missing)} pathway flags still missing after retries: {still_missing[:20]}")
        sys.exit(2)
    return flags


def main():
    ann = pd.read_csv(ROOT / "data/annotations/path_annotations.csv", dtype=str).fillna("")
    n_pos = int((ann.label == "1").sum()); n_neg = int((ann.label == "0").sum())
    need = n_pos - n_neg
    print(f"current positives={n_pos} negatives={n_neg} additional negatives needed={need}")

    paths = [json.loads(l) for l in open(EXP_PATHS)]
    evid = [json.loads(l) for l in open(EXP_EV)]
    ev_by_oldid = {}
    for p, e in zip(paths, evid):
        ev_by_oldid[tuple(p["nodes"])] = e
    print(f"expanded new paths: {len(paths)}")

    meta = pd.read_csv(ROOT / "data/enriched/gene_metadata.csv", dtype=str).fillna("")
    gene_text = {}
    for _, r in meta.iterrows():
        txt = (r["gene_name"] + " " + r["summary"]).lower()
        for s in {r["requested_symbol"].upper(), r["matched_symbol"].upper()}:
            if s:
                gene_text[s] = txt
    edges = pd.read_csv(ROOT / "data/graph/edges.csv", dtype=str).fillna("")
    edge_chan = {}
    for _, r in edges.iterrows():
        try:
            edge_chan[r["edge_id"]] = json.loads(r["evidence_channels"]) if r["evidence_channels"] else {}
        except Exception:
            edge_chan[r["edge_id"]] = {}

    excl = json.loads((ROOT / "data/candidate_paths/all_01.json").read_text())["non_cancer_disease_exclusions"]
    session = requests.Session()
    session.headers["User-Agent"] = "cancer_path_discovery collect_new_negatives (paper/source-verified labelling)"
    stids = {pw.replace("PATHWAY:", "") for p in paths for pw in p.get("pathways", [])}
    flags = fetch_flags(stids, session)

    def score_path(p):
        inter = 0
        for g in p.get("intermediate_proteins", []):
            txt = gene_text.get(g.upper(), "")
            if any(w in txt for w in TS_ONCO_WORDS):
                inter += 10
            elif any(w in txt for w in CANCER_WORDS):
                inter += 5
        inter = min(inter, 20)
        pw_ids = [x.replace("PATHWAY:", "") for x in p.get("pathways", [])]
        pw_names = [n.lower() for n in p.get("pathway_names", [])]
        disease = any(flags.get(s, {}).get("isInDisease") and s not in excl for s in pw_ids)
        hallmark = (not disease) and any(any(k in n for k in HALLMARK) for n in pw_names)
        if disease:
            kind, pw_score = "cancer_disease", 35
        elif hallmark:
            kind, pw_score = "hallmark_normal", 20
        elif pw_ids:
            kind, pw_score = "normal_only", 8
        else:
            kind, pw_score = "none", 0
        coh = max((len(v) for v in p.get("pathway_coverage", {}).values()), default=0)
        if coh >= 3:
            pw_score = min(40, pw_score + 5)
        vals = []
        for h in p.get("edges", []):
            comb = (h.get("combined_score_1000") or 0) / 1000.0
            ch = edge_chan.get(h.get("primary_edge_id", ""), {})
            sub = max(ch.get("experimental") or 0, ch.get("database") or 0)
            vals.append(0.5 * comb + 0.5 * sub)
        edge_score = 25 * (sum(vals) / len(vals)) if vals else 0.0
        total = inter + pw_score + edge_score
        if disease and total >= 55:
            tier = "strong_cancerous_evidence"
        elif disease:
            tier = "cancerous"
        elif hallmark and inter >= 10 and edge_score >= 17:
            tier = "likely_cancerous"
        elif hallmark or inter >= 10:
            tier = "uncertain"
        else:
            tier = "not_cancerous_evidence"
        return {"inter": inter, "pw_kind": kind, "pw_score": pw_score, "edge_score": round(edge_score, 2),
                "total": round(total, 2), "tier": tier}

    scored = [(p, score_path(p)) for p in paths]
    print("tier counts in expanded pool:", Counter(s["tier"] for _, s in scored))
    negatives = [(p, s) for p, s in scored if s["tier"] == "not_cancerous_evidence"]
    print(f"clean negatives (not_cancerous_evidence): {len(negatives)} (need {need})")

    # round-robin selection by source gene, deterministic within-group order
    by_src = defaultdict(list)
    for p, s in negatives:
        by_src[p["source_gene"]].append((p, s))
    for src in by_src:
        by_src[src].sort(key=lambda x: (x[0]["path_length"], -x[0].get("min_edge_score_1000", 0), tuple(x[0]["nodes"])))
    selected = []
    srcs = sorted(by_src)
    idx = {s: 0 for s in srcs}
    while len(selected) < need:
        progressed = False
        for src in srcs:
            if idx[src] < len(by_src[src]) and len(selected) < need:
                selected.append(by_src[src][idx[src]]); idx[src] += 1; progressed = True
        if not progressed:
            break
    print(f"selected new negatives: {len(selected)}")
    print("selected by source:", Counter(p["source_gene"] for p, _ in selected))
    print("selected by length:", Counter(p["path_length"] for p, _ in selected))
    if not selected:
        print("nothing appended"); return

    selected.sort(key=lambda x: tuple(x[0]["nodes"]))
    start = 5251
    # sanity: ensure start id unused
    existing_ids = set(ann["path_id"])
    while f"CP_{start:06d}" in existing_ids:
        start += 1
    new_paths, new_ev, ann_rows, src_rows = [], [], [], []
    for k, (p, s) in enumerate(selected):
        new_id = f"CP_{start + k:06d}"
        p2 = dict(p); p2["path_id"] = new_id
        p2["annotation_status"] = "annotated"; p2["annotation_label"] = "not_cancerous"
        p2["note"] = (f"Paper/source-verified negative collected for class balancing: Stage-2 replication tier="
                      f"not_cancerous_evidence (score {s['total']}/85: intermediates {s['inter']}/20, "
                      f"pathway {s['pw_score']}/40 kind={s['pw_kind']}, edges {s['edge_score']}/25); "
                      f"verified from STRING;Reactome;NCBI Gene sources.")
        new_paths.append(p2)
        e2 = dict(ev_by_oldid[tuple(p["nodes"])]); e2["path_id"] = new_id; new_ev.append(e2)
        ann_rows.append({"path_id": new_id, "label": "0", "validated_from_paper": "STRING;Reactome;NCBI Gene"})
        src_rows.append({"path_id": new_id, "path_genes": " -> ".join(p["gene_symbols"]), "label": "0",
                         "source_type": "database_source", "validated_from_paper": "STRING;Reactome;NCBI Gene",
                         "n_papers": 0, "papers": ""})

    with open(ROOT / "data/candidate_paths/candidate_paths.jsonl", "a") as f:
        for p in new_paths:
            f.write(json.dumps(p) + "\n")
    sys.path.insert(0, str(ROOT))
    from src.paths.evidence import ensure_path_evidence
    ensure_path_evidence(ROOT / "data/candidate_paths")
    with open(ROOT / "data/candidate_paths/path_evidence.jsonl", "a") as f:
        for e in new_ev:
            f.write(json.dumps(e) + "\n")
    with open(ROOT / "data/candidate_paths/candidate_paths.csv", "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(new_paths[0].keys()))
        for p in new_paths:
            row = {k: (json.dumps(v) if isinstance(v, (list, dict)) else v) for k, v in p.items()}
            w.writerow(row)
    with open(ROOT / "data/annotations/path_annotations.csv", "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["path_id", "label", "validated_from_paper"])
        w.writerows(ann_rows)
    with open(ROOT / "data/annotations/path_label_sources.csv", "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["path_id", "path_genes", "label", "source_type",
                                          "validated_from_paper", "n_papers", "papers"])
        w.writerows(src_rows)
    fin = pd.read_csv(ROOT / "data/annotations/path_annotations.csv", dtype=str).fillna("")
    print("APPENDED", len(new_paths), "new negatives; ids", new_paths[0]["path_id"], "->", new_paths[-1]["path_id"])
    print("final label counts:", fin["label"].value_counts().to_dict(), "total rows:", len(fin))


if __name__ == "__main__":
    main()
