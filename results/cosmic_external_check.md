# COSMIC Cancer Gene Census external check (evaluation-only)

Generated 2026-12-13T04:48:54+00:00 by `scripts/cosmic_external_check.py` from a locally downloaded CGC file (not redistributed).

- CGC genes parsed: 770
- Canonical endpoints present: 15/15 (missing: [])
- Positive paths with ≥1 CGC-driver intermediate: 3475/4343 (0.800); negative: 3335/4343 (0.768); Fisher OR=1.21, p=0.000288
- Unique intermediates in CGC: 94/232
- Mean stored test probability with CGC-driver intermediate: 0.6711 (n=1090); without: 0.5511 (n=276)
- Endpoint ROLE_IN_CANCER concordance: {'BRAF': {'oncogene, fusion': 1}, 'EGFR': {'oncogene': 1}, 'ERBB2': {'oncogene, fusion': 1}, 'KRAS': {'oncogene': 1}, 'MYC': {'oncogene, fusion': 1}, 'NRAS': {'oncogene': 1}, 'PIK3CA': {'oncogene': 1}, 'APC': {'TSG': 1}, 'ATM': {'TSG': 1}, 'BRCA1': {'TSG': 1}, 'BRCA2': {'TSG': 1}, 'CDH1': {'TSG': 1}, 'PTEN': {'TSG': 1}, 'RB1': {'TSG': 1}, 'TP53': {'oncogene, TSG, fusion': 1}}
