"""Additional public-interface, analysis and simulated-scheduler tests."""
import argparse
import csv
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import cpc
import cluster
from analysis import analyze, shape


class ReleaseTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.cfg = cpc.load(cpc.HERE/"examples/cloud6.json")
        self.cfg["geometry"] = str(cpc.HERE/"geometry/n6_d3_g0.txt")
        self.cfg["trajectories"] = 2
        self.config = self.root/"config.json"
        cpc.write_json(self.config, self.cfg)

    def tearDown(self):
        self.temp.cleanup()

    def test_bad_parameters(self):
        for key, value in (("level", -1), ("T", 0), ("epsilon", 0), ("a", 2),
                           ("crossing", "typo"), ("boundary_eta", 2), ("denominator", 0)):
            with self.subTest(key=key):
                cfg = json.loads(json.dumps(self.cfg))
                cfg["parameters"][key] = value
                cpc.write_json(self.config, cfg)
                with self.assertRaises(ValueError):
                    cpc.configuration(self.config)

    def test_rotated_shape_tensor(self):
        # Points +/- (1,1,0) and +/- (0,0,1): eigenvalues 1,.5,0.
        R, Q, eig, frac = shape([1,1,0, -1,-1,0, 0,0,1, 0,0,-1], 4, 3)
        self.assertAlmostEqual(R, 3)
        for actual, expected in zip(eig, [1,.5,0]):
            self.assertAlmostEqual(actual, expected)
        self.assertAlmostEqual(sum(frac), 1)
        self.assertAlmostEqual(frac[0], 2/3)
        R2, _, eig2, _ = shape([-1,-2, 1,-2, 1,2, -1,2], 4, 2)
        self.assertAlmostEqual(R2, 10)
        self.assertEqual(eig2, [4, 1])

    def test_first_event_counts_and_stopping_filter(self):
        # Synthetic event times deliberately test both causes and an unfinished path.
        self.cfg["trajectories"] = 3
        cpc.write_json(self.config, self.cfg)
        out = self.root/"events"
        for index, cause, time in ((0, "inner", .01), (1, "outer", .015)):
            cpc.run_one(self.config, out, index, 300, 1, 0)
            folder = out/f"path_{index:06d}"
            with (folder/"events.csv").open(newline="") as f:
                rows = list(csv.DictReader(f))
            for row in rows:
                row.update(event_cause=cause, event_time=str(time))
            with (folder/"events.csv").open("w", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
            receipt = cpc.load(folder/"COMPLETE.json")
            receipt["artifacts"]["events.csv"] = cpc.sha(folder/"events.csv")
            cpc.write_json(folder/"COMPLETE.json", receipt)
        analyze(out, 3, True)
        with (out/"analysis/probabilities.csv").open() as f:
            rows = [r for r in csv.DictReader(f) if int(r["k"]) == 6]
        self.assertEqual([(int(r["inward_count"]), int(r["outward_count"])) for r in rows],
                         [(0,0), (1,0), (1,1)])
        self.assertAlmostEqual(float(rows[-1]["Fa_lower"]), 1/3)
        self.assertAlmostEqual(float(rows[-1]["Fa_upper"]), 2/3)
        with (out/"analysis/geometry.csv").open() as f:
            for row in csv.DictReader(f):
                self.assertLessEqual(float(row["time"]), [.01,.015][int(row["trajectory_id"])] + 1e-12)

    def test_analysis_bounds_and_coordinate_provenance(self):
        out = self.root/"results"
        cpc.run_one(self.config, out, 0, 300, 1, 0)
        analyze(out, 5, True)
        with (out/"analysis/probabilities.csv").open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 25)
        for row in rows:
            self.assertAlmostEqual(float(row["Fa_upper"])-float(row["Fa_lower"]), .5)
            self.assertAlmostEqual(float(row["Fa_lower"])+float(row["Fb_lower"])+float(row["S_lower"]), .5)
        with (out/"analysis/geometry.csv").open() as f:
            shapes = list(csv.DictReader(f))
        self.assertGreater(len(shapes), 0)
        seen = set()
        for row in shapes:
            key = (row["trajectory_id"], row["k"], row["step"], row["time"])
            self.assertNotIn(key, seen)
            seen.add(key)
            Q = json.loads(row["Q_row_major"])
            self.assertAlmostEqual(float(row["R"]), int(row["k"])*sum(Q[i*3+i] for i in range(3))/2)

    def test_receipt_requires_full_inventory(self):
        out = self.root/"results"
        cpc.run_one(self.config, out, 0, 300, 1, 0)
        folder = out/"path_000000"
        receipt = cpc.load(folder/"COMPLETE.json")
        del receipt["artifacts"]["coordinates.jsonl"]
        cpc.write_json(folder/"COMPLETE.json", receipt)
        with self.assertRaises(ValueError):
            cpc.verify_complete(folder)

    def test_slurm_resources_and_safe_paths(self):
        spec = {"scheduler": {"minutes": 60, "memory": "2G", "account": "example",
                "partition": "cpu", "qos": "normal", "constraint": "cpu_type"},
                "package": "/tmp/a folder", "output": "/tmp/results folder", "python": "/usr/bin/python3"}
        cmd = cluster.sbatch_command(spec, Path("/tmp/config with spaces.json"), "0-7%2")
        for arg in ("--requeue", "--array=0-7%2", "--partition=cpu", "--qos=normal", "--constraint=cpu_type"):
            self.assertIn(arg, cmd)
        import shlex
        self.assertEqual(shlex.split(cmd[-1].removeprefix("--wrap=")),
                         ["/usr/bin/python3", str(Path("/tmp/a folder")/"cluster.py"),
                          "worker", str(Path("/tmp/config with spaces.json"))])

    def test_slurm_checkpoint_requeues_same_array_task(self):
        _, _, fingerprint = cpc.configuration(self.config)
        spec = {"config": str(self.config), "output": str(self.root/"result"),
                "configuration_sha256": fingerprint, "executable_sha256": cpc.sha(cpc.EXE),
                "scheduler": {"minutes": 60}}
        spec_path = self.root/"settings.json"
        cpc.write_json(spec_path, spec)
        with patch.dict(os.environ, {"SLURM_ARRAY_TASK_ID": "1", "SLURM_ARRAY_JOB_ID": "123"}), \
             patch.object(cpc, "run_one", return_value=75) as run, \
             patch.object(cluster.subprocess, "run") as scheduler:
            self.assertEqual(cluster.worker(spec_path), 0)
            scheduler.assert_called_once_with(["scontrol", "requeue", "123_1"], check=True)
            self.assertEqual(run.call_args.args[2:5], (1, 3480, 1))
        with patch.dict(os.environ, {"SLURM_ARRAY_TASK_ID": "1", "SLURM_ARRAY_JOB_ID": "123"}), \
             patch.object(cpc, "run_one", return_value=0), \
             patch.object(cluster.subprocess, "run") as scheduler:
            self.assertEqual(cluster.worker(spec_path), 0)
            scheduler.assert_not_called()


if __name__ == "__main__":
    unittest.main(verbosity=2)
