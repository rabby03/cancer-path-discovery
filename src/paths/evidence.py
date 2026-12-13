"""Automatic split/assembly of the large path-evidence file.

`path_evidence.jsonl` (~112 MB) exceeds GitHub's 100 MB single-file limit, so
in the repository it is stored as sequential line-boundary parts
(`path_evidence_part01.jsonl` …) plus a SHA-256 manifest
(`path_evidence_parts.json`).

- ``split_path_evidence`` is called automatically after generation
  (`generate_candidate_paths.py`) so fresh outputs are always pushable.
- ``assemble_path_evidence`` / ``ensure_path_evidence`` restore the original
  file on demand; pipeline entry points and `scripts/setup.sh` call it, so
  after cloning, simply running the setup (or any pipeline step that needs
  the file via `ensure_path_evidence`) reassembles it automatically.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

DEFAULT_MAX_BYTES = 25 * 1024 * 1024
ORIGINAL_NAME = "path_evidence.jsonl"
MANIFEST_NAME = "path_evidence_parts.json"


def _sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def split_path_evidence(evidence_path, max_bytes=DEFAULT_MAX_BYTES):
    """Split `evidence_path` into ≤max_bytes line-boundary parts + manifest. Returns manifest dict."""
    evidence_path = Path(evidence_path)
    parts, cur, cur_bytes, idx = [], [], 0, 1

    def flush():
        nonlocal idx, cur, cur_bytes
        if not cur:
            return
        data = b"".join(cur)
        name = f"path_evidence_part{idx:02d}.jsonl"
        (evidence_path.parent / name).write_bytes(data)
        parts.append({"file": name, "bytes": len(data), "sha256": _sha(data), "lines": len(cur)})
        idx += 1; cur, cur_bytes = [], 0

    with open(evidence_path, "rb") as f:
        for line in f:
            if cur and cur_bytes + len(line) > max_bytes:
                flush()
            cur.append(line); cur_bytes += len(line)
    flush()
    manifest = {
        "original_file": evidence_path.name,
        "original_bytes": evidence_path.stat().st_size,
        "original_sha256": _sha(evidence_path.read_bytes()),
        "n_lines": sum(p["lines"] for p in parts),
        "chunking": f"sequential line-boundary chunks, ≤{max_bytes} bytes each, concatenate in order",
        "parts": parts,
    }
    (evidence_path.parent / MANIFEST_NAME).write_text(json.dumps(manifest, indent=1))
    return manifest


def assemble_path_evidence(base_dir):
    """Return path to path_evidence.jsonl under base_dir, assembling from parts if needed.

    If the original exists it is returned unchanged. Otherwise parts are
    concatenated (verified against the manifest SHA-256 when present) and
    written atomically. Raises FileNotFoundError with regeneration guidance
    when neither the original nor any parts exist.
    """
    base = Path(base_dir)
    original = base / ORIGINAL_NAME
    if original.exists():
        return original
    manifest_path = base / MANIFEST_NAME
    part_files = sorted(base.glob("path_evidence_part*.jsonl"))
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text())
        part_files = [base / p["file"] for p in manifest["parts"]]
    if not part_files or not all(p.exists() for p in part_files):
        raise FileNotFoundError(
            f"{original} not found and its parts are missing under {base}. "
            "Regenerate with: python generate_candidate_paths.py")
    tmp = original.with_suffix(".jsonl.tmp")
    h = hashlib.sha256()
    with open(tmp, "wb") as out:
        for pf in part_files:
            data = pf.read_bytes()
            if manifest_path.exists():
                expected = next(p["sha256"] for p in manifest["parts"] if p["file"] == pf.name)
                if _sha(data) != expected:
                    tmp.unlink(missing_ok=True)
                    raise ValueError(f"SHA-256 mismatch in part {pf.name}; refusing to assemble corrupt evidence file")
            out.write(data); h.update(data)
    if manifest_path.exists() and h.hexdigest() != manifest["original_sha256"]:
        tmp.unlink(missing_ok=True)
        raise ValueError("Combined SHA-256 mismatch after assembly; refusing corrupt evidence file")
    tmp.replace(original)
    return original


# Alias used at pipeline entry points ("ensure the evidence file exists").
ensure_path_evidence = assemble_path_evidence
