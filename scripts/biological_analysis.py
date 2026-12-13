#!/usr/bin/env python
"""Biological interpretation analysis (Prompt 6).

From stored records only:
- intermediate-protein frequency by label and shared across source genes
- Reactome pathway enrichment (positive vs negative paths) with
  Benjamini-Hochberg correction
- 3 representative PMID-backed case studies with per-edge sentence proof
Writes results/reports/biological_analysis.md (+ CSV tables).
No causal claims are made for undirected STRING associations.
"""
import csv, json, sys
from collections import Counter, defaultdict
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.common import resolve, utc_now


def read_csv(p):
    with open(p, newline="", encoding="utf-8") as f: return list(csv.DictReader(f))


def bh(pvals):
    n = len(pvals); order = sorted(range(n), key=lambda i: pvals[i]); q = [0.0] * n
    running = 1.0
    for rank in range(n - 1, -1, -1):
        i = order[rank]; running = min(running, pvals[i] * n / (rank + 1)); q[i] = min(running, 1.0)
    return q


def main():
    paths = [json.loads(l) for l in open(resolve("data/candidate_paths/candidate_paths.jsonl"))]
    ann = {r["path_id"]: r for r in read_csv(resolve("data/annotations/path_annotations.csv"))}
    detailed = {r["path_id"]: r for r in read_csv(resolve("data/annotations/paper_validation_detailed.csv"))}
    preds = {r["path_id"]: r for r in read_csv(resolve("results/predictions/path_predictions.csv"))}
    by_id = {p["path_id"]: p for p in paths}
    out = resolve("results/reports"); out.mkdir(parents=True, exist_ok=True)

    # intermediate frequency by label + shared across sources
    freq = defaultdict(Counter); sources_of = defaultdict(set); lit_supported = defaultdict(int)
    for p in paths:
        lab = ann.get(p["path_id"], {}).get("label", "")
        for g in p["intermediate_proteins"]:
            freq[g][lab] += 1; sources_of[g].add(p["source_gene"])
            if p["path_id"] in detailed and detailed[p["path_id"]]["all_edges_supported"] == "True":
                lit_supported[g] += 1
    rows = []
    for g, c in freq.items():
        rows.append({"intermediate_protein": g, "n_positive_paths": c.get("1", 0), "n_negative_paths": c.get("0", 0),
                     "n_total": c.get("0", 0) + c.get("1", 0), "n_source_genes": len(sources_of[g]),
                     "source_genes": ";".join(sorted(sources_of[g])),
                     "n_pmid_backed_paths": lit_supported.get(g, 0)})
    rows.sort(key=lambda r: -r["n_total"])
    with open(out / "intermediate_frequency_by_label.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    # Reactome enrichment positive vs negative (Fisher exact per pathway)
    from scipy.stats import fisher_exact
    pw_counts = defaultdict(Counter); pw_names = {}
    for p in paths:
        lab = ann.get(p["path_id"], {}).get("label", "")
        for pw, name in zip(p["pathways"], p["pathway_names"]):
            pw_counts[pw][lab] += 1; pw_names[pw] = name
    npos = sum(1 for r in ann.values() if r["label"] == "1"); nneg = sum(1 for r in ann.values() if r["label"] == "0")
    enr = []
    for pw, c in pw_counts.items():
        a, b = c.get("1", 0), c.get("0", 0)
        if a + b < 10: continue
        _or, pv = fisher_exact([[a, npos - a], [b, nneg - b]], alternative="greater")
        enr.append({"pathway_id": pw, "pathway_name": pw_names[pw], "n_positive": a, "n_negative": b,
                    "frac_positive": round(a / npos, 4), "frac_negative": round(b / nneg, 4), "p_value": pv})
    for r, q in zip(enr, bh([r["p_value"] for r in enr])):
        r["q_value_BH"] = q
    enr.sort(key=lambda r: r["p_value"])
    with open(out / "pathway_enrichment.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(enr[0])); w.writeheader(); w.writerows(enr[:500])

    # case studies: PMID-backed positives, diverse sources, prefer test-predicted positives
    cand = [pid for pid, r in detailed.items() if r["label"] == "1" and pid in by_id]
    cand.sort(key=lambda pid: (0 if pid in preds else 1, len(by_id[pid]["gene_symbols"]), pid))
    chosen, used = [], set()
    for pid in cand:
        s = by_id[pid]["source_gene"]
        if s in used: continue
        chosen.append(pid); used.add(s)
        if len(chosen) == 3: break
    lines = [
        "# Biological interpretation analysis", "",
        f"Generated {utc_now()} by `scripts/biological_analysis.py` from stored records.",
        "Model confidence and evidence strength are reported separately and are not combined into a single score.",
        "STRING associations are undirected: edges below are associations with evidence, not activation/inhibition/causation.",
        "", "## Intermediate proteins", "",
        f"- Unique intermediates: {len(rows)}; most frequent overall: "
        + ", ".join(f"{r['intermediate_protein']} ({r['n_total']})" for r in rows[:10]) + ".",
        f"- Shared across the most source genes: "
        + ", ".join(f"{r['intermediate_protein']} ({r['n_source_genes']} sources)" for r in sorted(rows, key=lambda r: -r['n_source_genes'])[:5]) + ".",
        f"- Intermediates appearing in PMID-backed (fully edge-supported) paths: "
        + ", ".join(f"{r['intermediate_protein']} ({r['n_pmid_backed_paths']})" for r in sorted(rows, key=lambda r: -r['n_pmid_backed_paths'])[:5]) + ".",
        "", "Full table: `results/reports/intermediate_frequency_by_label.csv`.",
        "", "## Reactome pathway enrichment (positive vs negative paths)", "",
        f"Fisher exact test (greater), Benjamini-Hochberg correction over {len(enr)} tested pathways "
        f"(≥10 paths). Full table: `results/reports/pathway_enrichment.csv`. Top enriched:", "",
        "| Pathway | ID | Pos. paths | Neg. paths | q (BH) |",
        "|---|---|---|---|---|",
    ]
    for r in enr[:15]:
        lines.append(f"| {r['pathway_name']} | {r['pathway_id']} | {r['n_positive']} | {r['n_negative']} | {r['q_value_BH']:.3g} |")
    lines += ["", "## Case studies (PMID-backed, per-edge literature proof)", ""]
    for pid in chosen:
        p = by_id[pid]; d = detailed[pid]; proof = json.loads(d["edge_proof"])
        pred = preds.get(pid)
        lines.append(f"### {pid}: {' -> '.join(p['gene_symbols'])}")
        lines.append("")
        lines.append(f"- Model prediction (test split): " + (f"positive probability {float(pred['positive_probability']):.3f}" if pred else "not in test split"))
        lines.append(f"- Reactome context: {'; '.join(p['pathway_names'][:6]) if p['pathway_names'] else 'none recorded'}")
        for hop, (_pair, proof_e) in zip(p["edges"], proof.items()):
            if proof_e:
                lines.append(f"- Edge {hop['from']}–{hop['to']} ({'/'.join(hop['relations'])}, STRING score {hop['combined_score_1000']}): "
                             f"PMID:{proof_e['pmid']} — “{proof_e['sentence'][:260]}”")
            else:
                lines.append(f"- Edge {hop['from']}–{hop['to']}: no sentence-level proof recorded in detailed file.")
        lines.append("- Note: per-edge literature support does not by itself prove the complete path operates as a mechanism in any specific cancer type; no cancer-type context is recorded for this path.")
        lines.append("")
    lines += ["## Cancer context", "",
              "No per-path cancer-type annotation exists in the current dataset (`cancer_context` is null for all paths), so no pan-cancer or cancer-type-specific claim is made for individual paths. Pathway names above may indicate cancer-relevant processes but are context, not case-level evidence.", ""]
    (out / "biological_analysis.md").write_text("\n".join(lines))
    print(f"intermediates={len(rows)} pathways_tested={len(enr)} significant_q05={sum(1 for r in enr if r['q_value_BH']<0.05)}")
    print("case studies:", chosen)
    print("wrote results/reports/biological_analysis.md, intermediate_frequency_by_label.csv, pathway_enrichment.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
