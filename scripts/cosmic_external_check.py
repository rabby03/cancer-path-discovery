#!/usr/bin/env python
"""COSMIC Cancer Gene Census external check (evaluation-only).

COSMIC downloads require a registered account (https://cancer.sanger.ac.uk/cosmic/register).
This script does NOT handle credentials: download `cosmic_cancer_gene_census.csv`
from the COSMIC downloads page while logged in, place it at
data/external/cosmic_cancer_gene_census.csv (git-ignored; COSMIC data must not be
redistributed), then run:

    python scripts/cosmic_external_check.py

It reports only aggregated counts (endpoint coverage, driver-intermediate
enrichment in positive vs negative paths, mean stored test probabilities) —
no COSMIC gene list is written out, respecting COSMIC licensing.
"""
import csv, json, statistics, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from scipy.stats import fisher_exact
from src.common import resolve, utc_now, write_json

DEFAULT = resolve("data/external/cosmic_cancer_gene_census.csv")
TAR_DEFAULT = resolve("Cosmic_CancerGeneCensus_Tsv_v105_GRCh38.tar")
ENDPOINTS = ["BRAF", "EGFR", "ERBB2", "KRAS", "MYC", "NRAS", "PIK3CA",
             "APC", "ATM", "BRCA1", "BRCA2", "CDH1", "PTEN", "RB1", "TP53"]


def load_cgc(path):
    """Return (gene set, role-by-gene Counter dict) from a CGC CSV/TSV or COSMIC .tar archive."""
    import gzip, tarfile
    from collections import Counter, defaultdict
    path = Path(path)
    if tarfile.is_tarfile(path):
        t = tarfile.open(path)
        m = [x for x in t.getmembers() if x.name.endswith(".tsv.gz") or x.name.endswith(".tsv")][0]
        raw = t.extractfile(m).read()
        text = gzip.decompress(raw).decode("utf-8", errors="ignore") if m.name.endswith(".gz") else raw.decode("utf-8", errors="ignore")
        lines = text.splitlines()
    else:
        lines = path.read_text(encoding="utf-8-sig", errors="ignore").splitlines()
    rows = list(csv.DictReader(lines, delimiter="\t" if "\t" in lines[0] else ","))
    cols = {c.lower(): c for c in rows[0]}
    sym_col = next((cols[k] for k in ("gene_symbol", "gene symbol", "genesymbol", "symbol", "gene") if k in cols), None)
    if sym_col is None:
        raise ValueError(f"No gene-symbol column found in {path}; columns: {list(rows[0])}")
    role_col = cols.get("role_in_cancer") or cols.get("role in cancer")
    drivers = {str(r[sym_col]).strip().upper() for r in rows if str(r[sym_col]).strip()}
    roles = defaultdict(Counter)
    if role_col:
        for r in rows:
            roles[str(r[sym_col]).strip().upper()][str(r[role_col]).strip()] += 1
    return drivers, dict(roles)


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv", default=None, help="CGC CSV/TSV or COSMIC .tar archive (default: data/external CSV if present, else project-root GRCh38 tar)")
    a = ap.parse_args(argv)
    path = Path(a.csv) if a.csv else (DEFAULT if DEFAULT.exists() else TAR_DEFAULT)
    if not path.exists():
        print(f"COSMIC CGC file not found: {path}\n"
              "Register (free) at https://cancer.sanger.ac.uk/cosmic/register , log in, "
              "download the Cancer Gene Census CSV from the COSMIC downloads page, and place it there.\n"
              "The raw file is git-ignored and must not be redistributed (COSMIC licence).", file=sys.stderr)
        return 2
    drivers, roles = load_cgc(path)
    ann = {r["path_id"]: r["label"] for r in csv.DictReader(open(resolve("data/annotations/path_annotations.csv")))}
    paths = [json.loads(l) for l in open(resolve("data/candidate_paths/candidate_paths.jsonl"))]
    preds = {r["path_id"]: float(r["positive_probability"]) for r in csv.DictReader(open(resolve("results/predictions/path_predictions.csv")))}
    tab = {}
    for lab in ("1", "0"):
        pp = [p for p in paths if ann[p["path_id"]] == lab]
        withd = sum(1 for p in pp if any(g.upper() in drivers for g in p["intermediate_proteins"]))
        tab[lab] = [withd, len(pp) - withd]
    odds, pv = fisher_exact([[tab["1"][0], tab["1"][1]], [tab["0"][0], tab["0"][1]]])
    inter = {g for p in paths for g in p["intermediate_proteins"]}
    by_has = {}
    for has in (True, False):
        vals = [preds[p["path_id"]] for p in paths if p["path_id"] in preds
                and any(g.upper() in drivers for g in p["intermediate_proteins"]) == has]
        by_has[str(has)] = {"n": len(vals), "mean_probability": round(statistics.mean(vals), 4) if vals else None}
    out = {
        "generated_at": utc_now(), "source_file": str(path),
        "license_note": "COSMIC data under COSMIC licence (registration required); only aggregated counts reported here, raw gene list not redistributed.",
        "n_cgc_genes": len(drivers),
        "endpoints_in_cgc": sum(e in drivers for e in ENDPOINTS), "endpoints_total": 15,
        "endpoints_missing": [e for e in ENDPOINTS if e not in drivers],
        "paths_with_cgc_driver_intermediate_by_label": {k: {"with": v[0], "without": v[1]} for k, v in tab.items()},
        "fisher_odds_ratio_positive_vs_negative": float(odds), "fisher_p_value": float(pv),
        "unique_intermediates": len(inter), "unique_intermediates_in_cgc": sum(1 for g in inter if g.upper() in drivers),
        "test_probability_by_cgc_intermediate_presence": by_has,
        "endpoint_role_in_cancer": {e: dict(roles.get(e, {})) for e in ENDPOINTS},
        "use_note": "Evaluation-only external check; CGC membership was never used as a model feature or in annotation.",
    }
    write_json(resolve("results/cosmic_external_check.json"), out)
    lines = ["# COSMIC Cancer Gene Census external check (evaluation-only)", "",
             f"Generated {out['generated_at']} by `scripts/cosmic_external_check.py` from a locally downloaded CGC file (not redistributed).", "",
             f"- CGC genes parsed: {len(drivers)}",
             f"- Canonical endpoints present: {out['endpoints_in_cgc']}/15 (missing: {out['endpoints_missing']})",
             f"- Positive paths with ≥1 CGC-driver intermediate: {tab['1'][0]}/4343 ({tab['1'][0]/4343:.3f}); negative: {tab['0'][0]}/4343 ({tab['0'][0]/4343:.3f}); Fisher OR={odds:.2f}, p={pv:.3g}",
             f"- Unique intermediates in CGC: {out['unique_intermediates_in_cgc']}/{len(inter)}",
             f"- Mean stored test probability with CGC-driver intermediate: {by_has['True']['mean_probability']} (n={by_has['True']['n']}); without: {by_has['False']['mean_probability']} (n={by_has['False']['n']})",
             f"- Endpoint ROLE_IN_CANCER concordance: {out['endpoint_role_in_cancer']}", ""]
    (resolve("results/cosmic_external_check.md")).write_text("\n".join(lines))
    print(f"CGC genes={len(drivers)} endpoints={out['endpoints_in_cgc']}/15 OR={odds:.2f} p={pv:.3g}")
    print("wrote results/cosmic_external_check.{json,md} (aggregated counts only)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
