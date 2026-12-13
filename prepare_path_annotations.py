#!/usr/bin/env python
"""Create annotation template (all candidate paths pre-listed with label=unknown) and guide."""
import argparse, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from src.common import load_config, resolve, read_jsonl
from src.dataset.annotations import write_template


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__); ap.add_argument("--config")
    a = ap.parse_args(argv); cfg = load_config(a.config)
    pj = resolve(cfg["paths"]["paths_dir"]) / "candidate_paths.jsonl"
    ids = [p["path_id"] for p in read_jsonl(pj)] if pj.exists() else []
    ad = resolve(cfg["paths"]["annotations_dir"])
    write_template(ad / "path_annotations_template.csv", ids)
    print(f"template written with {len(ids)} candidate paths (all label=unknown). "
          f"Copy to path_annotations.csv, verify each label against its papers/sources, and "
          f"for labelled rows fill the single validated_from_paper column (PMID/source).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
