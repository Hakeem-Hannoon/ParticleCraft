"""Small local tests: run python test_package.py after building."""
import csv
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
import sys
import cpc


class PackageTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.folder = Path(self.temp.name)
        self.config = cpc.load(cpc.HERE / "examples/cloud6.json")
        self.config["geometry"] = str(cpc.HERE / "geometry/n6_d3_g0.txt")
        self.config["trajectories"] = 2
        self.path = self.folder / "example.json"
        cpc.write_json(self.path, self.config)

    def tearDown(self):
        self.temp.cleanup()

    def test_complete_reuse_and_partial_summary(self):
        out = self.folder/"results"
        self.assertEqual(cpc.run_one(self.path, out, 0, 300, 1, 0), 0)
        receipt = (out/"path_000000/COMPLETE.json").read_bytes()
        self.assertEqual(cpc.run_one(self.path, out, 0, 300, 1, 0), 0)
        self.assertEqual(receipt, (out/"path_000000/COMPLETE.json").read_bytes())
        cpc.summarize(out)
        with (out/"summary.csv").open() as f:
            rows = list(csv.DictReader(f))
        self.assertTrue(all(int(r["unresolved_paths"]) == 1 for r in rows))
        self.assertTrue(all(abs(float(r["contraction_fraction_upper"])-
                                float(r["contraction_fraction_lower"])-.5) < 1e-12 for r in rows))

    def test_changed_parameters_and_corruption_rejected(self):
        out = self.folder/"results"
        cpc.run_one(self.path, out, 0, 300, 1, 0)
        self.config["parameters"]["T"] = .03
        cpc.write_json(self.path, self.config)
        with self.assertRaises(ValueError):
            cpc.run_one(self.path, out, 0, 300, 1, 0)
        with (out/"path_000000/events.csv").open("a") as f:
            f.write("changed")
        with self.assertRaises(ValueError):
            cpc.verify_complete(out/"path_000000")

    def test_checkpoint_resume_matches_uninterrupted_path(self):
        out = self.folder/"baseline"
        cpc.run_one(self.path, out, 0, 300, 1, 0)
        baseline = out/"path_000000"
        command = cpc.load(baseline/"ATTEMPTS.json")[0]["command"]
        restart = self.folder/"restart"
        restart.mkdir()
        command[command.index("--out")+1] = str(restart/"events.csv")
        env = {k:v for k,v in os.environ.items() if not k.startswith("SDE_")}
        env.update(SDE_CHECKPOINT_DIR=str(restart), SDE_COORD_SAMPLES="32",
                   SDE_CONTINUE_TO_EVENT="1", SDE_CHECKPOINT_STEPS="7",
                   SDE_CHECKPOINT_TEST_EXIT="1", OMP_NUM_THREADS="1")
        p = subprocess.run(command, env=env, capture_output=True, text=True)
        self.assertEqual(p.returncode, 75, p.stderr)
        env.pop("SDE_CHECKPOINT_TEST_EXIT")
        p = subprocess.run(command, env=env, capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual((baseline/"coordinates.jsonl").read_bytes(), (restart/"coordinates.jsonl").read_bytes())
        def rows(path):
            with path.open() as f:
                return [{k:v for k,v in r.items() if k != "physical_path_wall_seconds"} for r in csv.DictReader(f)]
        self.assertEqual(rows(baseline/"events.csv"), rows(restart/"events.csv"))

    def test_concurrent_path_rejected(self):
        out = self.folder/"results"
        with cpc.exclusive(out/"path_000000"):
            with self.assertRaises(RuntimeError):
                cpc.run_one(self.path, out, 0, 300, 1, 0)

    def test_sweep_separates_configurations(self):
        other = self.folder / "second.json"
        config = dict(self.config, seed="20261020099")
        cpc.write_json(other, config)
        out = self.folder / "sweep"
        result = subprocess.run([sys.executable, str(cpc.HERE/"cpc.py"), "sweep",
                                 str(out), str(self.path), str(other)], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        receipts = list(out.glob("*/path_*/COMPLETE.json"))
        self.assertEqual(len(receipts), 4)
        self.assertEqual(len({cpc.load(p)["configuration_sha256"] for p in receipts}), 2)


if __name__ == "__main__":
    unittest.main(verbosity=2)
