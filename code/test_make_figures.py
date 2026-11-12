"""Exercise figure preparation against the checksum-verified supplied observations."""
import contextlib
import hashlib
import io
import json
from pathlib import Path
import shutil
import tempfile
import unittest

import make_figures

SOURCE = Path(__file__).resolve().parent.parent / "outputs/example-results/results"


def hashes(root):
    return {str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in root.rglob('*') if p.is_file()}


class FigurePreparationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def test_separate_output_preserves_every_input(self):
        before = hashes(SOURCE)
        output = self.root / "figures"
        with contextlib.redirect_stdout(io.StringIO()):
            make_figures.generate(SOURCE, output)
        self.assertEqual(hashes(SOURCE), before)
        self.assertEqual({p.name for p in output.iterdir()},
                         {"make_first_passage.m", "make_geometry.m", "FIGURE_INPUTS.json"})
        recorded = json.loads((output / "FIGURE_INPUTS.json").read_text())
        self.assertEqual(len(recorded), 769)
        for name, digest in recorded.items():
            self.assertEqual(before[name], digest)
        self.assertIn("data{3}", (output / "make_first_passage.m").read_text())
        self.assertNotIn("EMBEDDED_COORDINATES", (output / "make_geometry.m").read_text())

    def test_output_cannot_overlap_inputs_or_supplied_evidence(self):
        for output in [SOURCE, SOURCE / "figures", SOURCE.parent,
                       SOURCE.parent.parent / "validation/new-figures"]:
            with self.subTest(output=output):
                with self.assertRaisesRegex(ValueError, "separate"):
                    make_figures.generate(SOURCE, output)

    def test_corrupt_input_does_not_produce_partial_figures(self):
        source = self.root / "observations"
        shutil.copytree(SOURCE, source)
        events = source / "pair_k0/path_000000/events.csv"
        events.write_bytes(events.read_bytes() + b"corrupt")
        output = self.root / "figures"
        with self.assertRaises((ValueError, RuntimeError)):
            make_figures.generate(source, output)
        self.assertFalse(output.exists())


if __name__ == "__main__":
    unittest.main()
