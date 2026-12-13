#!/usr/bin/env python
"""Reassemble data/candidate_paths/path_evidence.jsonl from its parts.

The original file (~112 MB) exceeds GitHub's 100 MB single-file limit, so it
is stored as sequential ≤25 MiB line-boundary parts
(`path_evidence_part01.jsonl` … `path_evidence_part05.jsonl`, manifest with
per-part and combined SHA-256 in `path_evidence_parts.json`). Concatenate the
parts in order to restore the original file; the combined SHA-256 is verified.

Usage: python scripts/assemble_path_evidence.py [--check-only]
"""
import argparse, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.common import resolve
from src.paths.evidence import assemble_path_evidence


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check-only", action="store_true", help="assemble only if missing (default behaviour)")
    a = ap.parse_args(argv)
    out = assemble_path_evidence(resolve("data/candidate_paths"))
    print(f"path evidence ready: {out} ({out.stat().st_size} bytes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
