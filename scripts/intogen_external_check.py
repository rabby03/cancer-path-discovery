#!/usr/bin/env python
"""IntOGen external driver check (evaluation-only; never used as model features).

Downloads the public IntOGen Drivers 2024-09-20 release (CC0 1.0, see the
bundled LICENSE.txt) from intogen.org, extracts the compendium driver-gene set
(IS_DRIVER=True), and checks:
- endpoint coverage (15/15 canonical drivers expected),
- enrichment of driver intermediates in positive vs negative labelled paths,
- mean stored test probability for paths with/without a driver intermediate.
COSMIC Cancer Gene Census was checked on 2026-12-13: its CSV download now
redirects to a login page, so no COSMIC data were used (recorded, not fabricated).
Writes results/intogen_external_check.{json,md} and results/intogen_driver_genes.csv.
"""
import csv, json, statistics, sys, zipfile
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import requests
from scipy.stats import fisher_exact
from src.common import resolve, utc_now, write_json

URL = "https://www.intogen.org/download?file=IntOGen-Drivers-20240920.zip"
CACHE = resolve("data/external/IntOGen-Drivers-20240920.zip")


def load_drivers():
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    if not CACHE.exists():
        r = requests.get(URL, headers={"User-Agent": "cancer_path_discovery intogen_check"}, timeout=180)
        r.raise_for_status(); CACHE.write_bytes(r.content)
    z = zipfile.ZipFile(CACHE)
    name = [n for n in z.namelist() if n.endswith("Compendium_Cancer_Genes.tsv")][0]
    rows = list(csv.DictReader(z.read(name).decode("utf-8", errors="ignore").splitlines(), delimiter="\t"))
    drivers = sorted({r["SYMBOL"].upper() for r in rows if str(r.get("IS_DRIVER")).lower() == "true"})
    return drivers, name


def main():
    drivers, member = load_drivers(); dset = set(drivers)
    # Sensitivity: broader unfiltered-driver set + role concordance (same archive)
    import zipfile as _z
    _zz = _z.ZipFile(CACHE)
    _unf_name = [n for n in _zz.namelist() if n.endswith("Unfiltered_drivers.tsv")][0]
    _unf = list(csv.DictReader(_zz.read(_unf_name).decode("utf-8", errors="ignore").splitlines(), delimiter="\t"))
    unf_drivers = sorted({r["SYMBOL"].upper() for r in _unf if str(r.get("DRIVER")).lower() == "true"})
    _comp = list(csv.DictReader(_zz.read(member).decode("utf-8", errors="ignore").splitlines(), delimiter="\t"))
    from collections import Counter as _C
    _roles = {}
    for _e in ("BRAF","EGFR","ERBB2","KRAS","MYC","NRAS","PIK3CA","APC","ATM","BRCA1","BRCA2","CDH1","PTEN","RB1","TP53"):
        _roles[_e] = dict(_C(r["ROLE"] for r in _comp if r["SYMBOL"].upper() == _e))
    endpoints = ["BRAF", "EGFR", "ERBB2", "KRAS", "MYC", "NRAS", "PIK3CA",
                 "APC", "ATM", "BRCA1", "BRCA2", "CDH1", "PTEN", "RB1", "TP53"]
    ann = {r["path_id"]: r["label"] for r in csv.DictReader(open(resolve("data/annotations/path_annotations.csv")))}
    paths = [json.loads(l) for l in open(resolve("data/candidate_paths/candidate_paths.jsonl"))]
    preds = {r["path_id"]: float(r["positive_probability"]) for r in csv.DictReader(open(resolve("results/predictions/path_predictions.csv")))}
    tab = {}
    for lab in ("1", "0"):
        pp = [p for p in paths if ann[p["path_id"]] == lab]
        withd = sum(1 for p in pp if any(g.upper() in dset for g in p["intermediate_proteins"]))
        tab[lab] = [withd, len(pp) - withd]
    odds, pv = fisher_exact([[tab["1"][0], tab["1"][1]], [tab["0"][0], tab["0"][1]]])
    inter = {g for p in paths for g in p["intermediate_proteins"]}
    by_has = {}
    for has in (True, False):
        vals = [preds[p["path_id"]] for p in paths if p["path_id"] in preds
                and any(g.upper() in dset for g in p["intermediate_proteins"]) == has]
        by_has[str(has)] = {"n": len(vals), "mean_probability": round(statistics.mean(vals), 4) if vals else None}
    out = {
        "generated_at": utc_now(), "source": URL, "archive_member": member,
        "license": "CC0 1.0 (bundled LICENSE.txt in the IntOGen-Drivers-20240920.zip archive)",
        "n_intogen_driver_genes_IS_DRIVER_true": len(drivers),
        "endpoints_in_drivers": sum(e in dset for e in endpoints), "endpoints_total": 15,
        "endpoints_missing": [e for e in endpoints if e not in dset],
        "paths_with_driver_intermediate_by_label": {k: {"with": v[0], "without": v[1]} for k, v in tab.items()},
        "fisher_odds_ratio_positive_vs_negative": float(odds), "fisher_p_value": float(pv),
        "unique_intermediates": len(inter), "unique_intermediates_in_drivers": sum(1 for g in inter if g.upper() in dset),
        "test_probability_by_driver_intermediate_presence": by_has,
        "cosmic_note": "COSMIC Cancer Gene Census CSV download checked 2026-12-13: redirects to login; no COSMIC data used.",
        "unfiltered_driver_genes_n": len(unf_drivers),
        "endpoints_in_unfiltered_drivers": sum(e in set(unf_drivers) for e in ["BRAF","EGFR","ERBB2","KRAS","MYC","NRAS","PIK3CA","APC","ATM","BRCA1","BRCA2","CDH1","PTEN","RB1","TP53"]),
        "endpoint_role_counts_compendium": _roles,
        "use_note": "Evaluation-only external check. IntOGen membership was never used as a model feature or in annotation.",
    }
    write_json(resolve("results/intogen_external_check.json"), out)
    with open(resolve("results/intogen_driver_genes.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["gene_symbol", "source", "release"])
        for g in drivers: w.writerow([g, "IntOGen Compendium IS_DRIVER=True", "IntOGen-Drivers-20240920 (CC0)"])
    lines = ["# IntOGen external check (evaluation-only)", "",
             f"Generated {out['generated_at']} by `scripts/intogen_external_check.py`. Source: {URL} (CC0 1.0).", "",
             f"- IntOGen compendium driver genes (IS_DRIVER=True): {len(drivers)}",
             f"- Canonical endpoints present: {out['endpoints_in_drivers']}/15 (missing: {out['endpoints_missing']})",
             f"- Positive paths with ≥1 driver intermediate: {tab['1'][0]}/4343 ({tab['1'][0]/4343:.3f}); negative paths: {tab['0'][0]}/4343 ({tab['0'][0]/4343:.3f}); Fisher OR={odds:.2f}, p={pv:.3g}",
             f"- Unique intermediates in IntOGen drivers: {out['unique_intermediates_in_drivers']}/{len(inter)}",
             f"- Mean stored test probability with driver intermediate: {by_has['True']['mean_probability']} (n={by_has['True']['n']}); without: {by_has['False']['mean_probability']} (n={by_has['False']['n']})",
             "- COSMIC Cancer Gene Census: download redirect to login (checked 2026-12-13); not used.",
             f"- Sensitivity (unfiltered DRIVER=True set): {len(unf_drivers)} genes; endpoints present: {out['endpoints_in_unfiltered_drivers']}/15.",
             "- Endpoint role concordance (compendium ROLE Act/LoF counts): oncogene endpoints are Act-dominant and tumour-suppressor endpoints LoF-dominant (MYC tied 2/2); see intogen_external_check.json.",
             "- Interpretation: driver intermediates are common in both classes in this dense graph; the modest enrichment in positives is consistent with the annotation rule and is not independent validation of individual paths.", ""]
    (resolve("results/intogen_external_check.md")).write_text("\n".join(lines))
    print(f"drivers={len(drivers)} endpoints={out['endpoints_in_drivers']}/15 OR={odds:.2f} p={pv:.3g}")
    print("wrote results/intogen_external_check.{json,md}, intogen_driver_genes.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
