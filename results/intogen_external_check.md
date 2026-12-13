# IntOGen external check (evaluation-only)

Generated 2026-12-13T04:41:26+00:00 by `scripts/intogen_external_check.py`. Source: https://www.intogen.org/download?file=IntOGen-Drivers-20240920.zip (CC0 1.0).

- IntOGen compendium driver genes (IS_DRIVER=True): 633
- Canonical endpoints present: 15/15 (missing: [])
- Positive paths with ≥1 driver intermediate: 2954/4343 (0.680); negative paths: 2713/4343 (0.625); Fisher OR=1.28, p=6.31e-08
- Unique intermediates in IntOGen drivers: 68/232
- Mean stored test probability with driver intermediate: 0.7305 (n=895); without: 0.4879 (n=471)
- COSMIC Cancer Gene Census: download redirect to login (checked 2026-12-13); not used.
- Sensitivity (unfiltered DRIVER=True set): 1024 genes; endpoints present: 15/15.
- Endpoint role concordance (compendium ROLE Act/LoF counts): oncogene endpoints are Act-dominant and tumour-suppressor endpoints LoF-dominant (MYC tied 2/2); see intogen_external_check.json.
- Interpretation: driver intermediates are common in both classes in this dense graph; the modest enrichment in positives is consistent with the annotation rule and is not independent validation of individual paths.
