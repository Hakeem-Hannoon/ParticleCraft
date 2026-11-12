"""Verify supplied Fir results; optionally copy them to a working directory."""
import argparse
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "outputs/example-results"
MANIFEST_SHA256 = "0e22d5eecb1a3b608c301656682c9daa63368dfd474f57cf58e706ff3d92626e"


def prepare(output=None):
    source = SOURCE.resolve()
    destination = Path(output).resolve() if output is not None else None
    if destination is not None and (source == destination or source in destination.parents
                                   or destination in source.parents):
        raise ValueError("Choose an output folder separate from the supplied results.")
    raw_manifest = (source / "DOWNLOAD_MANIFEST.json").read_bytes()
    if hashlib.sha256(raw_manifest).hexdigest() != MANIFEST_SHA256:
        raise ValueError("The supplied sample manifest failed its checksum.")
    manifest = json.loads(raw_manifest)
    verified = []
    for name, digest in manifest.items():
        original = (source / name).resolve()
        target = (destination / name).resolve() if destination is not None else None
        if source not in original.parents or (target is not None and destination not in target.parents):
            raise ValueError("Unsafe sample path: " + name)
        raw = original.read_bytes()
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError("Sample file failed its checksum: " + name)
        if target is not None and target.exists() and hashlib.sha256(target.read_bytes()).hexdigest() != digest:
            raise ValueError("Existing sample file changed: " + str(target)
                             + "; choose a new --output folder.")
        verified.append((target, raw))
    if destination is None:
        print("Verified", len(manifest), "sample files in", source, "(no files copied)")
        return
    target_manifest = destination / "DOWNLOAD_MANIFEST.json"
    if target_manifest.is_symlink():
        raise ValueError("Output manifest must not be a symbolic link.")
    # Check every source and existing destination before copying any results.
    for target, raw in verified:
        target.parent.mkdir(parents=True, exist_ok=True)
        if not target.exists():
            target.write_bytes(raw)
    target_manifest.write_bytes(raw_manifest)
    print("Verified", len(manifest), "sample files in", destination)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verify-only", action="store_true", help="Verify without copying (the default)")
    mode.add_argument("--output", type=Path, help="Explicitly copy verified files to this directory")
    prepare(parser.parse_args().output)


if __name__ == "__main__":
    main()
