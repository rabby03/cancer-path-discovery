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


def fetch_citations(pmids):
    """Formatted 'PMID:n Author et al. (Year) Title. Journal.' per PMID (live PubMed efetch)."""
    import requests, xml.etree.ElementTree as ET
    out = {}
    uniq = sorted(set(pmids), key=int)
    sess = requests.Session(); sess.headers["User-Agent"] = "cancer_path_discovery annotation_citations"
    for i in range(0, len(uniq), 100):
        chunk = uniq[i:i + 100]
        if not chunk: continue
        r = sess.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                     params={"db": "pubmed", "id": ",".join(chunk), "retmode": "xml"}, timeout=90)
        root = ET.fromstring(r.content)
        for art in root.iter("PubmedArticle"):
            pm = art.find("./MedlineCitation/PMID").text.strip()
            A = art.find("./MedlineCitation/Article")
            t = A.find("ArticleTitle"); title = "".join(t.itertext()).strip() if t is not None else ""
            y = A.find("./Journal/JournalIssue/PubDate/Year")
            year = (y.text.strip()[:4] if y is not None and y.text else "")
            j = A.find("./Journal/Title"); journal = "".join(j.itertext()).strip() if j is not None else ""
            authors = []
            for a in A.findall("./AuthorList/Author"):
                ln = a.findtext("LastName") or ""
                if ln: authors.append(ln)
            auth = (authors[0] + " et al.") if len(authors) > 1 else (authors[0] if authors else "Unknown")
            out[pm] = f"PMID:{pm} {auth} ({year}) {title}. {journal}".strip()
    return out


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
    all_p = sorted({p for r in rows for p in r["all_citation_pmids"].split(";") if p.replace("PMID:", "").isdigit()})
    all_p = [p.replace("PMID:", "") for p in all_p]
    print(f"fetching formatted citations for {len(all_p)} unique PMIDs...", flush=True)
    cit = fetch_citations(all_p)
    for r in rows:
        ids = [p.replace("PMID:", "") for p in r["all_citation_pmids"].split(";") if p]
        r["formatted_citations"] = " | ".join(cit.get(p, f"PMID:{p}") for p in ids)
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
