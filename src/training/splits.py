"""Grouped (gene-disjoint) splitting. Never falls back to random path splitting."""
from __future__ import annotations
import random
from collections import defaultdict


class SplitError(ValueError):
    pass


def _groups(paths_meta: list[dict], mode: str) -> dict[str, list[int]]:
    """Return group_key -> sample indices.
    source_gene       : group by source gene (paths of one source gene never cross splits).
    strict_endpoints  : union-find over endpoint genes -> no endpoint gene shared between splits.
    strict_all_nodes  : union-find over ALL path genes -> no gene at all shared between splits."""
    if mode == "source_gene":
        g = defaultdict(list)
        for i, m in enumerate(paths_meta):
            g[m["source_gene"]].append(i)
        return dict(g)
    if mode not in ("strict_endpoints", "strict_all_nodes"):
        raise SplitError(f"unknown split mode {mode}")
    parent: dict = {}
    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    def union(a, b):
        parent[find(a)] = find(b)
    genes_of = []
    for m in paths_meta:
        gs = [m["source_gene"], m["target_gene"]] if mode == "strict_endpoints" else list(m["gene_symbols"])
        genes_of.append(gs)
        for x in gs[1:]:
            union(gs[0], x)
    comp = defaultdict(list)
    for i, gs in enumerate(genes_of):
        comp[find(gs[0])].append(i)
    return {f"component:{k}": v for k, v in comp.items()}


def grouped_split(paths_meta: list[dict], labels: list[int], fracs=(0.70, 0.15, 0.15), seed=42,
                  mode="source_gene", tol=0.10, max_tries=200):
    """Return {'train': idx, 'val': idx, 'test': idx}. Raises SplitError if infeasible."""
    n = len(paths_meta)
    groups = _groups(paths_meta, mode)
    if len(groups) < 3:
        raise SplitError(f"Only {len(groups)} group(s) under split mode '{mode}'; need >=3 to make train/val/test "
                         "splits without leakage. Add more reviewed paths/genes or use a less strict mode. "
                         "Random path-level splitting is intentionally not offered.")
    names = ["train", "val", "test"]
    best = None
    rng = random.Random(seed)
    keys = sorted(groups)
    for _ in range(max_tries):
        rng.shuffle(keys)
        order = sorted(keys, key=lambda k: -len(groups[k]) + rng.random() * 0.01)  # big groups first
        sizes = [0, 0, 0]; assign = {0: [], 1: [], 2: []}
        for k in order:
            deficits = [fracs[j] * n - sizes[j] for j in range(3)]
            j = max(range(3), key=lambda j: deficits[j])
            assign[j] += groups[k]; sizes[j] += len(groups[k])
        if min(sizes) == 0:
            continue
        ok_classes = all(len({labels[i] for i in assign[j]}) == 2 for j in range(3))
        err = max(abs(sizes[j] / n - fracs[j]) for j in range(3))
        cand = (not ok_classes, err)
        if best is None or cand < best[0]:
            best = (cand, assign)
        if ok_classes and err <= tol:
            break
    if best is None:
        raise SplitError("Could not produce three non-empty splits from the available groups.")
    (no_classes, err), assign = best
    if no_classes:
        raise SplitError("Cannot build gene-disjoint splits in which train, validation and test each contain both "
                         "classes (positive and negative). Annotate more paths / more diverse genes.")
    return {names[j]: sorted(assign[j]) for j in range(3)}, {"mode": mode, "max_fraction_error": err,
                                                           "n_groups": len(groups)}


def detect_leakage(split_idx: dict, paths_meta: list[dict], mode="source_gene") -> dict:
    """Report overlaps. For source_gene mode leakage = shared source genes or duplicate/identical paths."""
    def genes(j, kind):
        s = set()
        for i in split_idx[j]:
            m = paths_meta[i]
            s |= {"source": {m["source_gene"]}, "target": {m["target_gene"]},
                  "endpoint": {m["source_gene"], m["target_gene"]}, "all": set(m["gene_symbols"])}[kind]
        return s
    names = list(split_idx)
    rep = {"pairs": {}, "duplicate_path_ids_across_splits": 0, "duplicate_node_sequences_across_splits": 0}
    for a in range(len(names)):
        for b in range(a + 1, len(names)):
            x, y = names[a], names[b]
            rep["pairs"][f"{x}-{y}"] = {k: len(genes(x, k) & genes(y, k)) for k in ("source", "target", "endpoint", "all")}
    seen_id, seen_seq = {}, {}
    for j in names:
        for i in split_idx[j]:
            m = paths_meta[i]
            for d, key, name in ((seen_id, m["path_id"], "duplicate_path_ids_across_splits"),
                                 (seen_seq, tuple(m["nodes"]), "duplicate_node_sequences_across_splits")):
                if key in d and d[key] != j:
                    rep[name] += 1
                d.setdefault(key, j)
    required = {"source_gene": "source", "strict_endpoints": "endpoint", "strict_all_nodes": "all"}[mode]
    rep["required_disjoint_scope"] = required
    rep["leakage_detected"] = (any(v[required] > 0 for v in rep["pairs"].values()) or
                               rep["duplicate_path_ids_across_splits"] > 0 or rep["duplicate_node_sequences_across_splits"] > 0)
    return rep
