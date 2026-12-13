"""Paper/source-verified path annotations: template, validation, loading. Unknown != negative.

Simplified schema (single validation column):
    path_id,label,validated_from_paper
- label: 1 = paper/source evidence supports the path, 0 = paper/source evidence
  refutes it, unknown/blank = insufficient evidence (excluded).
- validated_from_paper: required for every labelled (0/1) row. The PMID(s)
  or source identifier(s) (e.g. "PMID:12345;PMID:67890") from which the
  label was verified. This is the ONLY validation column.
"""
from __future__ import annotations
from pathlib import Path
import pandas as pd

COLUMNS = ["path_id", "label", "validated_from_paper"]
UNKNOWN_TOKENS = {"", "unknown", "nan", "na", "none"}


class AnnotationError(ValueError):
    pass


def validate_annotations(df: pd.DataFrame, known_path_ids: set[str] | None = None) -> list[str]:
    errs = []
    miss = [c for c in COLUMNS if c not in df.columns]
    if miss:
        return [f"missing columns: {miss}"]
    if df["path_id"].duplicated().any():
        errs.append(f"duplicate path_id rows: {df['path_id'][df['path_id'].duplicated()].tolist()[:5]}")
    for i, r in df.iterrows():
        lab = str(r["label"]).strip().lower()
        if lab not in UNKNOWN_TOKENS | {"0", "1"}:
            errs.append(f"row {i}: invalid label '{r['label']}' (use 1, 0 or unknown)")
            continue
        if known_path_ids is not None and r["path_id"] not in known_path_ids:
            errs.append(f"row {i}: path_id {r['path_id']} not in candidate paths")
        if lab in {"0", "1"} and str(r["validated_from_paper"]).strip().lower() in ("", "nan", "none", "null"):
            errs.append(f"row {i}: labelled row requires validated_from_paper")
    return errs


def load_reviewed(path, known_path_ids=None) -> pd.DataFrame:
    """Return only rows labelled 0/1. Raises AnnotationError on invalid files."""
    p = Path(path)
    if not p.exists():
        raise AnnotationError(f"Reviewed annotation file not found: {p}. Training requires manually reviewed "
                              "path labels with validated_from_paper filled (see "
                              "data/annotations/PATH_ANNOTATION_GUIDE.md). Labels are never auto-generated.")
    df = pd.read_csv(p, dtype=str).fillna("")
    errs = validate_annotations(df, known_path_ids)
    if errs:
        raise AnnotationError("Invalid annotation file:\n  " + "\n  ".join(errs[:20]))
    lab = df["label"].str.strip().str.lower()
    out = df[lab.isin(["0", "1"])].copy()
    out["label"] = out["label"].str.strip().astype(int)
    return out.reset_index(drop=True)


def write_template(path, path_ids=()):
    p = Path(path); p.parent.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame({c: [""] * len(path_ids) for c in COLUMNS}); df["path_id"] = list(path_ids)
    df["label"] = "unknown" if len(path_ids) else df["label"]
    df.to_csv(p, index=False)
