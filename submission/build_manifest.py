#!/usr/bin/env python3
# Copyright 2026 Xiao Huang. Apache-2.0 License.
"""Build deterministic SHA-256 manifest.json for PC-013785 repository."""

import hashlib
import json
import os

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXCLUDE_FILES = {"manifest.json", "check_output.txt"}
EXCLUDE_DIRS = {".git", "__pycache__"}


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_manifest() -> dict:
    entries = {}
    for root, dirs, files in os.walk(REPO_ROOT):
        dirs[:] = sorted(d for d in dirs if d not in EXCLUDE_DIRS)
        for fn in sorted(files):
            if fn.endswith((".pyc", ".pyo")):
                continue
            full = os.path.join(root, fn)
            rel = os.path.relpath(full, REPO_ROOT).replace(os.sep, "/")
            if rel in EXCLUDE_FILES:
                continue
            entries[rel] = {
                "sha256": sha256_file(full),
                "bytes": os.path.getsize(full),
            }
    return {
        "problem": "PC-013785",
        "file_count": len(entries),
        "files": entries,
    }


def main() -> None:
    manifest = build_manifest()
    out_path = os.path.join(REPO_ROOT, "manifest.json")
    with open(out_path, "w") as f:
        json.dump(manifest, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"Wrote {os.path.relpath(out_path, REPO_ROOT)} ({manifest['file_count']} files)")


if __name__ == "__main__":
    main()
