#!/usr/bin/env python
"""Compare shortest-first per-pair truncation vs stratified sampling (Prompt 2).

IMPORTANT limitation (recorded in the output): the available pool is the
already-capped final dataset (8,686 paths), so this comparison measures the
selection step applied to that pool, not de novo enumeration. It does not
replace the published candidate set. Selection never uses labels; labels are
used only afterwards to *describe* the resulting distributions.
"""
import csv, json, sys, time
from collections import Counter
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.common import resolve, utc_now, write_json
from src.paths.path_generator import generate_candidate_paths
from src.paths.sampling import stratified_sample_paths


def trunc_shortest(paths, cap=20):
    by_pair = {}
    for p in sorted(paths, key=lambda p: (p["source_gene"], p["target_gene"], p["path_length"],
                                          -(p.get("mean_edge_score_1000") or 0), p["path_id"])):
        by_pair.setdefault((p["source_gene"], p["target_gene"]), []).append(p)
    return [p for v in by_pair.values() for p in v[:cap]]


def describe(name, rows, ann):
    labs = Counter(ann.get(p["path_id"], {}).get("label", "") for p in rows)
    return {
        "strategy": name, "n_paths": len(rows),
        "by_length": {str(k): v for k, v in sorted(Counter(p["path_length"] for p in rows).items())},
        "label_counts_descriptive_only": dict(labs),
        "positive_fraction_descriptive_only": (labs.get("1", 0) / len(rows) if rows else None),
        "unique_intermediates": len({g for p in rows for g in p.get("intermediate_proteins", [])}),
        "mean_edge_score_1000": round(sum(p.get("mean_edge_score_1000") or 0 for p in rows) / len(rows), 1) if rows else None,
        "pairs_covered": len({(p["source_gene"], p["target_gene"]) for p in rows}),
    }


def main():
    paths = [json.loads(l) for l in open(resolve("data/candidate_paths/candidate_paths.jsonl"))]
    ann = {r["path_id"]: r for r in csv.DictReader(open(resolve("data/annotations/path_annotations.csv")))}
    cap = 20
    t0 = time.time(); base = trunc_shortest(paths, cap); t_base = time.time() - t0
    t0 = time.time(); strat, stats = stratified_sample_paths(paths, per_pair_cap=cap, seed=42); t_strat = time.time() - t0
    out = {
        "generated_at": utc_now(),
        "pool": "data/candidate_paths/candidate_paths.jsonl (8,686 paths; itself generated under the 50/pair shortest-first cap - see limitation)",
        "limitation": ("The pool is already cap-truncated, so this compares selection strategies on a biased pool; "
                       "it does not estimate full-graph coverage. De novo stratified enumeration would require "
                       "raising/removing the generator cap with the new sampler integrated into DFS ordering."),
        "per_pair_cap_compared": cap,
        "shortest_first_truncation": {**describe("shortest_first_top20_per_pair", base, ann), "runtime_s": round(t_base, 3)},
        "stratified_sampling": {**describe("length_stratified_diversity_seed42", strat, ann), "runtime_s": round(t_strat, 3), "sampler_stats": stats},
        "full_pool_descriptive": describe("full_pool_8686", paths, ann),
    }
    rp = resolve("reports"); rp.mkdir(parents=True, exist_ok=True)
    write_json(rp / "sampling_comparison.json", out)
    lines = ["# Candidate-path sampling comparison (Prompt 2)", "",
             f"Generated {out['generated_at']} with `scripts/compare_path_sampling.py`.", "",
             "> Limitation: " + out["limitation"], "",
             "| Strategy | Paths | By hop count | Pos. fraction (descriptive) | Unique intermediates | Mean STRING score | Runtime (s) |",
             "|---|---|---|---|---|---|---|"]
    for key in ("shortest_first_truncation", "stratified_sampling", "full_pool_descriptive"):
        d = out[key]
        lines.append(f"| {d['strategy']} | {d['n_paths']} | {d['by_length']} | {d['positive_fraction_descriptive_only']:.3f} | "
                     f"{d['unique_intermediates']} | {d['mean_edge_score_1000']} | {d.get('runtime_s', '—')} |")
    lines.append("")
    (rp / "sampling_comparison.md").write_text("\n".join(lines))
    print(json.dumps({k: out[k] for k in ("shortest_first_truncation", "stratified_sampling")}, indent=1)[:1500])
    print("wrote reports/sampling_comparison.{json,md}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
