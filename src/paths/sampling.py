"""Reproducible stratified candidate-path sampling (Prompt 2).

The generator's per-pair cap keeps the shortest/highest-evidence paths first,
which biases length and evidence-strength distributions. This sampler instead
selects, per endpoint pair, a length-stratified subset with a seeded shuffle
and a greedy diversity bonus for introducing new intermediate proteins.
Selection never uses path labels.
"""
from __future__ import annotations

import random
from collections import Counter, defaultdict


def stratified_sample_paths(paths, per_pair_cap=20, seed=42):
    """Select up to ``per_pair_cap`` paths per (source, target) pair.

    Within each pair, candidates are grouped by hop count; selection cycles
    through length strata (shortest first within each stratum after a seeded
    shuffle) and greedily prefers paths whose intermediate proteins are not
    yet covered for that pair. Returns (selected, stats).
    """
    rng = random.Random(seed)
    by_pair = defaultdict(list)
    for p in paths:
        by_pair[(p["source_gene"], p["target_gene"])].append(p)
    selected = []
    for pair in sorted(by_pair):
        pool = list(by_pair[pair])
        rng.shuffle(pool)
        by_len = defaultdict(list)
        for p in pool:
            by_len[p["path_length"]].append(p)
        for lst in by_len.values():
            lst.sort(key=lambda p: (-(p.get("mean_edge_score_1000") or 0), p["path_id"]))
        covered, chosen = set(), []
        lengths = sorted(by_len)
        while len(chosen) < per_pair_cap and any(by_len[l] for l in lengths):
            for length in lengths:
                if len(chosen) >= per_pair_cap or not by_len[length]:
                    continue
                lst = by_len[length]
                # prefer the candidate adding the most new intermediates within this stratum head
                head = lst[:5]
                pick = max(head, key=lambda p: (len(set(p.get("intermediate_proteins", [])) - covered),
                                                p.get("mean_edge_score_1000") or 0))
                lst.remove(pick); chosen.append(pick)
                covered |= set(pick.get("intermediate_proteins", []))
        selected.extend(chosen)
    stats = {
        "seed": seed, "per_pair_cap": per_pair_cap, "n_pool_paths": len(paths),
        "n_selected": len(selected),
        "n_pairs": len(by_pair),
        "by_length": {str(k): v for k, v in sorted(Counter(p["path_length"] for p in selected).items())},
        "unique_intermediates_selected": len({g for p in selected for g in p.get("intermediate_proteins", [])}),
        "mean_edge_score_selected": (sum(p.get("mean_edge_score_1000") or 0 for p in selected) / len(selected) if selected else None),
    }
    return selected, stats
