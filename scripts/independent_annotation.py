#!/usr/bin/env python
"""Independent literature validation sample (Prompt 3).

Stratified sample of database-backed TEST-split paths; per-edge fresh PubMed
searches (cancer+mechanism query); three-way outcome 1/0/U per protocol in
reports/independent_validation_protocol.md. Evaluates the stored GNN test
predictions on decided cases only. Writes data/validation/independent_annotation_sample.csv
and reports/independent_validation_report.md. No retraining; no fabricated PMIDs.
"""
import csv, json, random, re, sys, time
from collections import Counter
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import requests, xml.etree.ElementTree as ET
from src.common import resolve, utc_now, write_json
from src.evaluation.metrics import compute_metrics, mcc_sensitivity_specificity

MECH = ["interact", "phosphorylat", "bind", "regulat", "activat", "inhibit", "complex", "mediat",
        "recruit", "associat", "ubiquitin", "degrade", "stabil", "signal", "translocat"]
ES = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
EF = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
S = requests.Session(); S.headers["User-Agent"] = "cancer_path_discovery independent_annotation (literature verification)"


def gene_pat(g):
    return r"\bp53\b|\btp53\b" if g.upper() == "TP53" else rf"(?<![A-Za-z0-9]){re.escape(g.lower())}(?![A-Za-z0-9])"


def search_pair(a, b):
    ga = '("TP53"[Title/Abstract] OR "p53"[Title/Abstract])' if a.upper() == "TP53" else f'"{a}"[Title/Abstract]'
    gb = '("TP53"[Title/Abstract] OR "p53"[Title/Abstract])' if b.upper() == "TP53" else f'"{b}"[Title/Abstract]'
    term = (f"({ga} AND {gb} AND (cancer OR carcinoma OR tumor OR tumour OR neoplasm OR malignancy) AND "
            f"(interact* OR phosphorylat* OR bind* OR regulat* OR activat* OR inhibit* OR complex OR mediat* OR "
            f"recruit* OR associat* OR ubiquitin* OR degrad* OR stabil* OR signal*))")
    r = S.get(ES, params={"db": "pubmed", "term": term, "retmode": "json", "retmax": 5, "sort": "relevance"}, timeout=60)
    r.raise_for_status()
    return r.json().get("esearchresult", {}).get("idlist", [])


def fetch(pmids):
    out = {}
    for i in range(0, len(pmids), 100):
        chunk = pmids[i:i + 100]
        if not chunk: continue
        r = S.get(EF, params={"db": "pubmed", "id": ",".join(chunk), "retmode": "xml"}, timeout=90)
        root = ET.fromstring(r.content)
        for art in root.iter("PubmedArticle"):
            pm = art.find("./MedlineCitation/PMID").text.strip()
            t = art.find("./MedlineCitation/Article/ArticleTitle")
            title = "".join(t.itertext()).strip() if t is not None else ""
            ab = " ".join("".join(a.itertext()) for a in art.findall("./MedlineCitation/Article/Abstract/AbstractText")).strip()
            ab = re.split(r"\bAbbreviations\s*:", ab, flags=re.I)[0]
            out[pm] = (title, ab)
        time.sleep(0.35)
    return out


def edge_support(a, b, cache):
    for pm, (title, ab) in cache.items():
        for sent in ([title] if title else []) + [x for x in re.split(r"(?<=[.!?])\s+", ab) if x.strip()]:
            low = sent.lower()
            if re.search(gene_pat(a), low) and re.search(gene_pat(b), low) and \
               (sent == title or any(v in low for v in MECH)):
                return pm, re.sub(r"\s+", " ", sent)[:300], sent == title
    return "", "", False


def main(n_per_class=40, seed=42):
    ann = {r["path_id"]: r for r in csv.DictReader(open(resolve("data/annotations/path_annotations.csv")))}
    src = {r["path_id"]: r for r in csv.DictReader(open(resolve("data/annotations/path_label_sources.csv")))}
    split = json.loads((resolve("results/metrics/split_assignment.json")).read_text())
    preds = {r["path_id"]: r for r in csv.DictReader(open(resolve("results/predictions/path_predictions.csv")))}
    paths = {p["path_id"]: p for p in (json.loads(l) for l in open(resolve("data/candidate_paths/candidate_paths.jsonl")))}
    rng = random.Random(seed)
    sample = []
    for lab in ("1", "0"):
        pool = [pid for pid in split["test"] if ann.get(pid, {}).get("label") == lab and src.get(pid, {}).get("source_type") == "database_source"]
        rng.shuffle(pool); sample += pool[:n_per_class]
    pair_pmids, pair_status = {}, {}
    needed = sorted({(paths[pid]["gene_symbols"][i], paths[pid]["gene_symbols"][i + 1]) for pid in sample
                     for i in range(len(paths[pid]["gene_symbols"]) - 1)})
    print(f"sample={len(sample)} unique edges={len(needed)}", flush=True)
    for a, b in needed:
        try:
            pair_pmids[(a, b)] = search_pair(a, b); pair_status[(a, b)] = "ok"
        except Exception as e:
            pair_pmids[(a, b)] = []; pair_status[(a, b)] = f"failed:{type(e).__name__}"
        time.sleep(0.35)
    cache = fetch(sorted({pm for v in pair_pmids.values() for pm in v}))
    rows, decided_y, decided_p = [], [], []
    for pid in sample:
        p = paths[pid]; genes = p["gene_symbols"]
        edge_rows, supported = [], 0
        for i in range(len(genes) - 1):
            a, b = genes[i], genes[i + 1]
            sub = {pm: cache[pm] for pm in pair_pmids.get((a, b), []) if pm in cache}
            pm, sent, is_title = edge_support(a, b, sub) if pair_status.get((a, b)) == "ok" else ("", "", False)
            if pm: supported += 1
            edge_rows.append({"edge": f"{a}-{b}", "pmid": pm, "sentence": sent, "is_title": is_title,
                              "search_status": pair_status.get((a, b), "")})
        n = len(genes) - 1
        decision = "1" if supported == n else ("0" if supported == 0 else "U")
        prob = float(preds[pid]["positive_probability"]) if pid in preds else None
        rows.append({"path_id": pid, "path_genes": "->".join(genes), "source_gene": genes[0], "target_gene": genes[-1],
                     "original_label": ann[pid]["label"], "independent_decision": decision,
                     "edges_supported": f"{supported}/{n}",
                     "edge_pmids": ";".join(e["pmid"] for e in edge_rows if e["pmid"]),
                     "edge_sentences": " | ".join(e["sentence"] for e in edge_rows if e["sentence"]),
                     "model_positive_probability": prob if prob is not None else "",
                     "complete_path_single_paper": "not_assessed"})
        if decision in ("0", "1") and prob is not None:
            decided_y.append(int(decision)); decided_p.append(prob)
    out_dir = resolve("data/validation"); out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "independent_annotation_sample.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    metrics = compute_metrics(decided_y, decided_p) if decided_y and len(set(decided_y)) == 2 else {}
    extra = mcc_sensitivity_specificity(decided_y, decided_p) if decided_y else {}
    counts = Counter(r["independent_decision"] for r in rows)
    summary = {"generated_at": utc_now(), "seed": seed, "n_per_class_sampled": n_per_class,
               "n_sampled": len(rows), "decision_counts": dict(counts),
               "n_decided_with_model_prediction": len(decided_y),
               "model_metrics_on_decided": metrics, "model_extra": extra,
               "protocol": "reports/independent_validation_protocol.md",
               "limitation": "Single automated literature pass; no second reviewer, so no agreement statistic. Edge-supported decision does not imply complete-path-in-context support."}
    write_json(resolve("reports/independent_validation_summary.json"), summary)
    lines = ["# Independent validation report (Prompt 3)", "", summary["limitation"], "",
             f"- Sampled: {len(rows)} database-backed test paths (40 label-1 + 40 label-0 by original annotation, seed 42).",
             f"- Independent decisions: {dict(counts)} (1=all edges supported, 0=no edge supported, U=partial/unresolved).",
             f"- Decided cases with model predictions: {len(decided_y)}."]
    if metrics:
        lines += ["", f"Model vs independent decisions: accuracy {metrics['accuracy']:.3f}, balanced accuracy {metrics['balanced_accuracy']:.3f}, "
                  f"macro-F1 {metrics['macro_f1']:.3f}, ROC-AUC {metrics['roc_auc']:.3f}, MCC {extra.get('mcc')}, "
                  f"sensitivity {extra.get('sensitivity')}, specificity {extra.get('specificity')}.",
                  f"Confusion matrix: {metrics['confusion_matrix']['matrix']}"]
    else:
        lines.append("- Model metrics on decided cases: not computable (too few decided cases or single class).")
    lines += ["", "Per-path PMIDs, sentences and decisions: `data/validation/independent_annotation_sample.csv`.", ""]
    (resolve("reports/independent_validation_report.md")).write_text("\n".join(lines))
    print(f"decisions={dict(counts)} decided_with_pred={len(decided_y)}")
    if metrics: print(f"acc={metrics['accuracy']:.3f} balacc={metrics['balanced_accuracy']:.3f} macroF1={metrics['macro_f1']:.3f} ROC={metrics['roc_auc']}")
    print("wrote data/validation/independent_annotation_sample.csv, reports/independent_validation_{summary.json,report.md}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
