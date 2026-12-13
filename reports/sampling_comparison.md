# Candidate-path sampling comparison (Prompt 2)

Generated 2026-12-13T03:39:29+00:00 with `scripts/compare_path_sampling.py`.

> Limitation: The pool is already cap-truncated, so this compares selection strategies on a biased pool; it does not estimate full-graph coverage. De novo stratified enumeration would require raising/removing the generator cap with the new sampler integrated into DFS ordering.

| Strategy | Paths | By hop count | Pos. fraction (descriptive) | Unique intermediates | Mean STRING score | Runtime (s) |
|---|---|---|---|---|---|---|
| shortest_first_top20_per_pair | 2100 | {'1': 70, '2': 1306, '3': 724} | 0.747 | 197 | 937.4 | 0.023 |
| length_stratified_diversity_seed42 | 2100 | {'1': 70, '2': 827, '3': 948, '4': 255} | 0.703 | 196 | 958.9 | 0.052 |
| full_pool_8686 | 8686 | {'1': 70, '2': 1573, '3': 6619, '4': 424} | 0.500 | 232 | 924.3 | — |
