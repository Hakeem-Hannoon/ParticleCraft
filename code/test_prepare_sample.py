"""Integrity and overwrite protection for sample preparation, without a compiler."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import prepare_sample


class PrepareSampleTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.source = self.root / "source"
        self.source.mkdir()
        self.output = self.root / "copy"
        self.observations = {"inputs/settings.json": b'{"seed":"123"}\n',
                             "results/events.csv": b"event,time\ninner,0.5\n"}
        for name, raw in self.observations.items():
            path = self.source / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(raw)
        self.manifest = self.source / "DOWNLOAD_MANIFEST.json"
        self.manifest.write_text(json.dumps({name: hashlib.sha256(raw).hexdigest()
                                             for name, raw in self.observations.items()}))
        self.patch_source = patch.object(prepare_sample, "SOURCE", self.source)
        self.patch_source.start()
        self.addCleanup(self.patch_source.stop)
        self.pin_manifest()

    def pin_manifest(self):
        p = patch.object(prepare_sample, "MANIFEST_SHA256",
                         hashlib.sha256(self.manifest.read_bytes()).hexdigest())
        p.start()
        self.addCleanup(p.stop)

    def test_copy_preserves_bytes_and_allows_repeat(self):
        prepare_sample.prepare(self.output)
        prepare_sample.prepare(self.output)
        for name, raw in self.observations.items():
            self.assertEqual((self.output / name).read_bytes(), raw)
            self.assertEqual((self.source / name).read_bytes(), raw)
        self.assertEqual((self.output / self.manifest.name).read_bytes(),
                         self.manifest.read_bytes())

    def test_verify_only_preserves_source_and_creates_no_copy(self):
        before = {str(p.relative_to(self.root)): p.read_bytes()
                  for p in self.root.rglob('*') if p.is_file()}
        prepare_sample.prepare()
        after = {str(p.relative_to(self.root)): p.read_bytes()
                 for p in self.root.rglob('*') if p.is_file()}
        self.assertEqual(before, after)
        self.assertFalse(self.output.exists())

    def test_verify_only_detects_corruption(self):
        (self.source / "results/events.csv").write_bytes(b"corrupt")
        with self.assertRaisesRegex(ValueError, "Sample file failed"):
            prepare_sample.prepare()

    def test_modified_manifest_is_rejected(self):
        self.manifest.write_text("{}")
        with self.assertRaisesRegex(ValueError, "manifest failed"):
            prepare_sample.prepare(self.output)
        self.assertFalse(self.output.exists())

    def test_corrupt_source_copies_nothing(self):
        (self.source / "results/events.csv").write_bytes(b"corrupt")
        with self.assertRaisesRegex(ValueError, "Sample file failed"):
            prepare_sample.prepare(self.output)
        self.assertFalse(self.output.exists())

    def test_missing_source_copies_nothing(self):
        (self.source / "results/events.csv").unlink()
        with self.assertRaises(FileNotFoundError):
            prepare_sample.prepare(self.output)
        self.assertFalse(self.output.exists())

    def test_existing_changed_result_is_preserved(self):
        target = self.output / "results/events.csv"
        target.parent.mkdir(parents=True)
        target.write_bytes(b"my observations")
        with self.assertRaisesRegex(ValueError, "Existing sample file changed"):
            prepare_sample.prepare(self.output)
        self.assertEqual(target.read_bytes(), b"my observations")
        self.assertFalse((self.output / "inputs/settings.json").exists())

    def test_source_overlap_is_rejected(self):
        for output in (self.source, self.source / "child", self.root):
            with self.subTest(output=output):
                with self.assertRaisesRegex(ValueError, "separate"):
                    prepare_sample.prepare(output)

    def test_traversal_in_manifest_is_rejected(self):
        self.manifest.write_text(json.dumps({"../outside": hashlib.sha256(b"x").hexdigest()}))
        self.pin_manifest()
        with self.assertRaisesRegex(ValueError, "Unsafe sample path"):
            prepare_sample.prepare(self.output)
        self.assertFalse(self.output.exists())

    def test_output_symlink_cannot_escape_destination(self):
        outside = self.root / "outside"
        outside.mkdir()
        self.output.mkdir()
        try:
            (self.output / "inputs").symlink_to(outside, target_is_directory=True)
        except (OSError, NotImplementedError):
            self.skipTest("Symbolic links unavailable")
        with self.assertRaisesRegex(ValueError, "Unsafe sample path"):
            prepare_sample.prepare(self.output)
        self.assertEqual(list(outside.iterdir()), [])

    def test_output_manifest_symlink_cannot_overwrite_other_file(self):
        outside = self.root / "outside.json"
        outside.write_bytes(b"keep me")
        self.output.mkdir()
        try:
            (self.output / self.manifest.name).symlink_to(outside)
        except (OSError, NotImplementedError):
            self.skipTest("Symbolic links unavailable")
        with self.assertRaisesRegex(ValueError, "symbolic link"):
            prepare_sample.prepare(self.output)
        self.assertEqual(outside.read_bytes(), b"keep me")


if __name__ == "__main__":
    unittest.main()
