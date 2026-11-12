"""Verify the SHA-256 checksums of the distributed research files."""
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]


def main():
    manifest = json.loads((ROOT / "docs/FILE_MANIFEST.json").read_text())
    failures = []
    for name, expected in manifest["sha256"].items():
        path = ROOT / name
        if not path.is_file():
            failures.append(f"Missing: {name}")
        elif hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            failures.append(f"Changed: {name}")
    if failures:
        print("\n".join(failures), file=sys.stderr)
        return 1
    print(f"Verified {len(manifest['sha256'])} research files: all checksums match.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
