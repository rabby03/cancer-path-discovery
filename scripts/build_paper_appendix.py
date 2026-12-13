#!/usr/bin/env python
"""Generate the paper appendix for report.tex from the current annotations.

- Fetches full citation metadata (authors/title/journal/year) from PubMed for
  every PMID recorded in path_annotations.csv (validated_from_paper) or in the
  pre-simplification backup (supporting_publications).
- Writes data/annotations/path_label_sources.csv: one row per path with its
  label and full source list (easy spreadsheet view).
- Inserts into report.tex, between GENERATED markers before \\end{document}:
  Appendix A longtable of ALL 5,250 paths (id, genes, label, source) and a
  References section citing every unique paper. Re-running replaces the
  previously generated block.
"""
from __future__ import annotations
import json, re, time
from pathlib import Path

import pandas as pd
import requests
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent.parent
ANN = ROOT / "data/annotations/path_annotations.csv"
BAK = ROOT / "data/annotations/path_annotations_full_backup_before_schema_simplification.csv"
PATHS = ROOT / "data/candidate_paths/candidate_paths.jsonl"
OUT_CSV = ROOT / "data/annotations/path_label_sources.csv"
TEX = ROOT / "report.tex"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
BEGIN = "% BEGIN GENERATED APPENDIX (scripts/build_paper_appendix.py)"
END = "% END GENERATED APPENDIX"


def pmids_in(s):
    return re.findall(r"PMID:\s*(\d+)", str(s))


def esc(s):
    import unicodedata
    s = str(s or "")
    for k, v in {"β": "beta", "α": "alpha", "γ": "gamma", "δ": "delta", "κ": "kappa",
                 "–": "-", "—": "-", "‘": "'", "’": "'", "“": '"', "”": '"', "±": "+/-"}.items():
        s = s.replace(k, v)
    s = unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode("ascii")
    return (s.replace("\\", " ").replace("&", "\\&").replace("%", "\\%")
             .replace("#", "\\#").replace("_", "\\_").replace("{", " ").replace("}", " "))


def fetch_citations(pmids, session):
    out = {}
    pmids = sorted(set(pmids), key=int)
    for i in range(0, len(pmids), 100):
        chunk = pmids[i:i + 100]
        r = session.get(EFETCH, params={"db": "pubmed", "id": ",".join(chunk),
                                        "retmode": "xml"}, timeout=90)
        r.raise_for_status()
        root = ET.fromstring(r.content)
        for art in root.iter("PubmedArticle"):
            pm_el = art.find("./MedlineCitation/PMID")
            if pm_el is None or not pm_el.text:
                continue
            pm = pm_el.text.strip()
            art_el = art.find("./MedlineCitation/Article")
            t_el = art.find("./MedlineCitation/Article/ArticleTitle")
            title = "".join(t_el.itertext()).strip() if t_el is not None else "(title unavailable)"
            j_el = art.find("./MedlineCitation/Article/Journal/Title")
            journal = "".join(j_el.itertext()).strip() if j_el is not None else ""
            y_el = art.find("./MedlineCitation/Article/Journal/JournalIssue/PubDate/Year")
            if y_el is None:
                y_el = art.find("./MedlineCitation/Article/ArticleDate/Year")
            year = y_el.text.strip() if y_el is not None and y_el.text else "n.d."
            authors = []
            for au in art.findall("./MedlineCitation/Article/AuthorList/Author"):
                ln = au.find("LastName"); ini = au.find("Initials")
                if ln is not None and ln.text:
                    authors.append(f"{ln.text} {ini.text if ini is not None and ini.text else ''}".strip())
            auth = ", ".join(authors[:3]) + (" et al." if len(authors) > 3 else "")
            out[pm] = {"authors": auth or "Authors unavailable", "title": title,
                       "journal": journal, "year": year}
        time.sleep(0.4)
        print(f"  fetched {min(i + 100, len(pmids))}/{len(pmids)}")
    return out


def main():
    ann = pd.read_csv(ANN, dtype=str).fillna("")
    bak = pd.read_csv(BAK, dtype=str).fillna("") if BAK.exists() else pd.DataFrame()
    paths = {}
    for line in open(PATHS):
        p = json.loads(line)
        paths[p["path_id"]] = p["gene_symbols"]

    all_pmids = set()
    for s in ann["validated_from_paper"]:
        all_pmids.update(pmids_in(s))
    if len(bak) and "supporting_publications" in bak:
        bak = bak[bak["path_id"].isin(set(ann["path_id"]))]  # only remaining (labelled) paths
        for s in bak["supporting_publications"]:
            all_pmids.update(pmids_in(s))
    print(f"unique PMIDs to cite: {len(all_pmids)}")
    session = requests.Session()
    session.headers["User-Agent"] = "cancer_path_discovery build_paper_appendix"
    cites = fetch_citations(sorted(all_pmids), session)
    print(f"citations fetched: {len(cites)}")

    def title_of(pm):
        c = cites.get(pm)
        return f"{c['authors']} ({c['year']}) {c['title']}" if c else "PMID not fetched (no title)"

    # ---- supplementary per-path source CSV (easy to read in a spreadsheet)
    rows = []
    for _, r in ann.iterrows():
        pm = []
        for x in pmids_in(r["validated_from_paper"]):
            if x not in pm:
                pm.append(x)
        src_type = "paper_pmids" if pm else ("database_source" if r["validated_from_paper"] else "blank_unknown")
        rows.append({
            "path_id": r["path_id"],
            "path_genes": " -> ".join(paths.get(r["path_id"], [])),
            "label": r["label"],
            "source_type": src_type,
            "validated_from_paper": r["validated_from_paper"],
            "n_papers": len(pm),
            "papers": " | ".join(f"PMID:{x}: {title_of(x)}" for x in pm),
        })
    sup = pd.DataFrame(rows)
    sup.to_csv(OUT_CSV, index=False)
    print("supplementary CSV:", OUT_CSV, sup.shape,
          sup["source_type"].value_counts().to_dict())

    # ---- appendix longtable (all paths, compact source display)
    def source_display(r):
        pm = []
        for x in pmids_in(r["validated_from_paper"]):
            if x not in pm:
                pm.append(x)
        if pm:
            d = f"PMID:{pm[0]}"
            return d + (f" (+{len(pm)-1} more)" if len(pm) > 1 else "")
        return r["validated_from_paper"] or "---"

    lines = [BEGIN,
             r"\section*{Appendix A: Complete path list with label and source paper}",
             r"\label{sec:appendix-paths}",
             ("Every remaining candidate path is listed once with its genes, its paper/source-verified label "
              "(1 = cancerous, 0 = not-cancerous; the 81 paths that remained unknown after annotation "
              "were removed from all active dataset files, leaving 5{,}169 labelled paths), and its source: "
              "the first validating paper (PMID, with the count of further papers in parentheses) or, "
              "where no PMID was recorded, the database source identifiers from the earlier scoring stages "
              "(STRING/Reactome/NCBI Gene). Full per-path paper lists with titles are in the supplementary "
              "file \texttt{data/annotations/path\_label\_sources.csv}. All labels are verified from "
              "papers/sources; ``validated\_from\_paper'' records the verifying paper PMID(s) or "
              "database source identifier(s) for each path."),
             r"\begingroup\footnotesize",
             r"\begin{longtable}{@{}p{1.6cm}p{6.2cm}p{1.3cm}p{5.2cm}@{}}",
             r"\toprule",
             r"Path ID & Path (genes) & Label & Source (validated\_from\_paper) \\",
             r"\midrule",
             r"\endfirsthead",
             r"\toprule",
             r"Path ID & Path (genes) & Label & Source (validated\_from\_paper) \\",
             r"\midrule",
             r"\endhead",
             r"\bottomrule",
             r"\endfoot",
             r"\endlastfoot"]
    for _, r in ann.iterrows():
        genes = " $\\rightarrow$ ".join(paths.get(r["path_id"], []))
        lines.append(f"{esc(r['path_id'])} & {genes} & {esc(r['label'])} & {esc(source_display(r))} \\\\")
    lines += [r"\end{longtable}", r"\endgroup", "",
              r"\section*{References}",
              "All papers recorded as validating sources in the annotation "
              "files (every unique PMID in the current \texttt{validated\_from\_paper} column or the "
              "pre-simplification \texttt{supporting\_publications}), sorted by PMID. "
              "Database resources without a specific paper are identified by name in Appendix A "
              "(STRING: \\url{https://string-db.org}; Reactome: \\url{https://reactome.org}; "
              "NCBI Gene/MyGene.info: \\url{https://mygene.info}).",
              r"\begin{thebibliography}{9999}"]
    for pm in sorted(cites, key=int):
        c = cites[pm]
        lines.append(
            f"\\bibitem{{pmid:{pm}}} {esc(c['authors'])}. {esc(c['title'])} "
            f"\\emph{{{esc(c['journal'])}}}, {esc(c['year'])}. "
            f"PMID:{pm}. \\url{{https://pubmed.ncbi.nlm.nih.gov/{pm}/}}")
    missing = sorted(set(all_pmids) - set(cites), key=int)
    for pm in missing:
        lines.append(f"\\bibitem{{pmid:{pm}}} PMID:{pm}. \\url{{https://pubmed.ncbi.nlm.nih.gov/{pm}/}} (metadata unavailable)")
    lines += [r"\end{thebibliography}", END]
    block = "\n".join(lines) + "\n"

    tex = TEX.read_text()
    if BEGIN in tex and END in tex:
        tex = tex[:tex.index(BEGIN)].rstrip() + "\n\n" + block + "\n" + tex[tex.index(r"\end{document}"):]
    else:
        tex = tex.replace(r"\end{document}", block + "\n" + r"\end{document}")
    TEX.write_text(tex)
    print(f"report.tex updated ({len(tex)} chars); bibliography entries: {len(cites) + len(missing)}")


if __name__ == "__main__":
    main()
