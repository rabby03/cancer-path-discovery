#!/usr/bin/env python
"""Build the per-path annotation-citations file.

One row per labelled path (8,686) with every citation we have for it:
- validated_from_paper from path_annotations.csv (PMIDs and/or database sources)
- per-edge supporting PMIDs from paper_validation_detailed.csv (309 paths)
- per-edge supporting PMIDs from the independent validation sample
  (data/validation/independent_annotation_sample.csv, when present)
Labels are never changed; this file only records provenance citations.
Writes data/annotations/annotation_citations.csv.
"""
import csv, json, re, sys
from collections import Counter
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.common import resolve


def pmids_of(s):
    return re.findall(r"PMID:\s*(\d+)", s or "")


def main():
    ann = list(csv.DictReader(open(resolve("data/annotations/path_annotations.csv"))))
    detailed = {}
    dp = resolve("data/annotations/paper_validation_detailed.csv")
    if dp.exists():
        detailed = {r["path_id"]: r for r in csv.DictReader(open(dp))}
    indep = {}
    ip = resolve("data/validation/independent_annotation_sample.csv")
    if ip.exists():
        indep = {r["path_id"]: r for r in csv.DictReader(open(ip))}
    rows = []
    for r in ann:
        pid = r["path_id"]
        original = pmids_of(r.get("validated_from_paper", ""))
        proof_pmids = []
        if pid in detailed:
            try:
                proof = json.loads(detailed[pid].get("edge_proof", "{}"))
                proof_pmids = sorted({v["pmid"] for v in proof.values() if v and v.get("pmid")}, key=int)
            except Exception:
                proof_pmids = []
        indep_pmids = sorted(set(re.findall(r"\d+", indep[pid].get("edge_pmids", ""))), key=int) if pid in indep else []
        all_pmids = sorted(set(original) | set(proof_pmids) | set(indep_pmids), key=int)
        db_sources = [t.strip() for t in (r.get("validated_from_paper", "") or "").split(";")
                      if t.strip() and not t.strip().startswith("PMID:")]
        rows.append({
            "path_id": pid, "label": r["label"],
            "database_citations": ";".join(db_sources),
            "annotation_pmids": ";".join(f"PMID:{p}" for p in original),
            "detailed_proof_pmids": ";".join(f"PMID:{p}" for p in proof_pmids),
            "independent_sample_pmids": ";".join(f"PMID:{p}" for p in indep_pmids),
            "all_citation_pmids": ";".join(f"PMID:{p}" for p in all_pmids),
            "n_paper_citations": len(all_pmids),
            "has_paper_citation": "yes" if all_pmids else "no",
        })
    out = resolve("data/annotations/annotation_citations.csv")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    with_paper = sum(1 for r in rows if r["has_paper_citation"] == "yes")
    print(f"rows={len(rows)} with_paper_citation={with_paper} database_only={len(rows)-with_paper}")
    print(f"citation counts: {Counter(r['n_paper_citations'] for r in rows).most_common(5)}")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
