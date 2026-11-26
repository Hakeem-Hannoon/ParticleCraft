"""Build, run, and summarize the CPC particle solver. Python standard library only."""
import argparse
import contextlib
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time

VERSION = "0.2.0-rc1"

HERE = Path(__file__).resolve().parent
INPUTS = HERE / "examples"
EXE = HERE / "build" / ("particles.exe" if os.name == "nt" else "particles")
ALLOWED = {
    "n", "d", "kappa", "denominator", "T", "a", "b", "hmax", "level", "epsilon",
    "c_brown", "c_drift", "c_stiff", "drift_multiplier", "boundary_eta",
    "boundary_factor", "crossing", "interaction", "method", "tag_boundaries", "tags",
}
VALID_CAUSES = {"inner", "shifted_inner", "outer", "shifted_outer", "horizon"}


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for part in iter(lambda: f.read(1024 * 1024), b""):
            h.update(part)
    return h.hexdigest()


def write_json(path, value):
    path = Path(path)
    temp = path.with_name(path.name + ".tmp")
    temp.write_text(json.dumps(value, indent=2, allow_nan=False), encoding="utf-8")
    os.replace(temp, path)


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


@contextlib.contextmanager
def exclusive(folder):
    """OS lock; automatically released even if Python is terminated."""
    folder.mkdir(parents=True, exist_ok=True)
    f = (folder / "run.lock").open("a+b")
    f.seek(0, 2)
    if f.tell() == 0:
        f.write(b"0")
        f.flush()
    f.seek(0)
    try:
        if os.name == "nt":
            import msvcrt
            msvcrt.locking(f.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl
            fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        f.close()
        raise RuntimeError(f"Another process is using {folder}") from None
    try:
        yield
    finally:
        f.close()


def build(cc):
    compiler = shutil.which(cc)
    if not compiler:
        raise RuntimeError(f"C compiler '{cc}' was not found. Install GCC or Clang, then repeat build.")
    EXE.parent.mkdir(exist_ok=True)
    command = [compiler, "-O3", "-std=c99", "-Wall", "-Wextra",
               str(HERE / "src/sde_large.c"), "-o", str(EXE), "-lm"]
    subprocess.run(command, check=True)
    write_json(EXE.parent / "BUILD.json", {
        "command": command, "compiler": subprocess.check_output([compiler, "--version"], text=True),
        "platform": platform.platform(), "processor": platform.processor(),
        "logical_cpus": os.cpu_count(), "python": platform.python_version(),
        "executable_sha256": sha(EXE),
        "sources": {p.name: sha(p) for p in sorted((HERE / "src").iterdir()) if p.is_file()},
    })
    print("Built", EXE)


def configuration(path):
    path = Path(path).resolve()
    cfg = load(path)
    cfg.setdefault("rng", "threefry4x64-20")
    if cfg["rng"] not in ("threefry4x64-20", "rc1"):
        raise ValueError("rng must be threefry4x64-20 or rc1.")
    if set(cfg) - {"rng"} != {"parameters", "geometry", "seed", "trajectories", "coordinate_samples"}:
        raise ValueError("Example JSON needs parameters, geometry, seed, trajectories, coordinate_samples.")
    if set(cfg["parameters"]) - ALLOWED:
        raise ValueError("Unknown parameter: " + str(set(cfg["parameters"]) - ALLOWED))
    # Explicit parameters avoid inherited numerical defaults.
    required = {"n", "d", "kappa", "denominator", "T", "a", "b", "hmax", "level",
                "epsilon", "c_brown", "c_drift", "c_stiff", "drift_multiplier",
                "boundary_eta", "boundary_factor", "crossing", "interaction",
                "method", "tag_boundaries", "tags"}
    if set(cfg["parameters"]) != required:
        raise ValueError("Provide every numerical parameter listed in code/examples/cloud6.json.")
    if not isinstance(cfg["seed"], str) or not cfg["seed"].isdigit() or int(cfg["seed"]) >= 2**64:
        raise ValueError("seed must be a decimal string representing an unsigned 64-bit integer.")
    for key in ("trajectories", "coordinate_samples"):
        if type(cfg[key]) is not int or not 1 <= cfg[key] <= 1000000:
            raise ValueError(f"{key} must be an integer between 1 and 1000000.")
    p = cfg["parameters"]
    if type(p["n"]) is not int or p["n"] < 2 or type(p["d"]) is not int or not 2 <= p["d"] <= 128:
        raise ValueError("Require integer N>=2 and 2<=d<=128.")
    if p["interaction"] not in ("capped", "softened") or p["method"] != "heun":
        raise ValueError("This simple interface supports regularized Heun: capped or softened.")
    for name in ("kappa", "T", "a", "b", "hmax", "epsilon", "c_brown", "c_drift",
                 "c_stiff", "drift_multiplier", "boundary_eta", "boundary_factor"):
        value = p[name]
        if type(value) not in (int, float) or not math.isfinite(value):
            raise ValueError(f"{name} must be a finite number.")
    for name in ("T", "hmax", "epsilon", "c_brown", "c_drift", "c_stiff",
                 "drift_multiplier"):
        if p[name] <= 0:
            raise ValueError(f"{name} must be positive.")
    if p["kappa"] < 0 or not 0 < p["a"] < p["b"]:
        raise ValueError("Require kappa>=0 and 0<a<b.")
    if type(p["level"]) is not int or not 0 <= p["level"] <= 40:
        raise ValueError("level must be an integer from 0 through 40.")
    if type(p["denominator"]) is not int or p["denominator"] < 1:
        raise ValueError("denominator must be a positive integer.")
    if p["boundary_factor"] < 0:
        raise ValueError("boundary_factor must be nonnegative.")
    if not 0 <= p["boundary_eta"] <= 1:
        raise ValueError("boundary_eta must be between 0 and 1.")
    if p["crossing"] not in ("endpoint", "shift"):
        raise ValueError("The public interface supports endpoint or shift detection.")
    if p["tag_boundaries"] not in ("scaled", "single"):
        raise ValueError("tag_boundaries must be scaled or single.")
    tags = p["tags"]
    if not isinstance(tags, list) or not tags or len(tags) > 32 or len(tags) != len(set(tags)):
        raise ValueError("tags must list 1..32 distinct subset sizes.")
    if any(type(k) is not int or not 2 <= k <= p["n"] for k in tags):
        raise ValueError("Each subset size must be an integer between 2 and N.")
    if p["tag_boundaries"] == "single" and len(tags) != 1:
        raise ValueError("single observation levels require exactly one subset size.")
    geometry = (path.parent / cfg["geometry"]).resolve()
    coordinates = [float(x) for x in geometry.read_text().split()]
    if len(coordinates) != p["n"] * p["d"] or not all(math.isfinite(x) for x in coordinates):
        raise ValueError("Geometry must contain exactly N*d finite coordinates.")
    identity = {**cfg, "geometry": sha(geometry)}
    if cfg["rng"] == "rc1":
        del identity["rng"]  # Historical receipts predate the explicit stream selector.
    fingerprint = hashlib.sha256(json.dumps(identity, sort_keys=True, allow_nan=False).encode()).hexdigest()
    return cfg, geometry, fingerprint


def verify_complete(folder):
    receipt = load(folder / "COMPLETE.json")
    required = {"events.csv", "events.csv.meta.json", "coordinates.jsonl",
                "CONFIG.json", "geometry.txt", "BUILD.json"}
    if set(receipt["artifacts"]) != required:
        raise ValueError(f"Incomplete artifact inventory: {folder}")
    for name, checksum in receipt["artifacts"].items():
        if Path(name).name != name or sha(folder / name) != checksum:
            raise ValueError(f"Completed output failed its checksum: {folder / name}")
    return receipt


def run_one(config_path, out, index, slice_seconds, max_slices, retries):
    if not EXE.is_file():
        raise RuntimeError("Build first: python code/cpc.py build")
    if not (EXE.parent / "BUILD.json").is_file() or load(EXE.parent / "BUILD.json")["executable_sha256"] != sha(EXE):
        raise RuntimeError("Executable/build record mismatch. Repeat: python code/cpc.py build")
    cfg, geometry, fingerprint = configuration(config_path)
    if not 0 <= index < cfg["trajectories"]:
        raise ValueError("Trajectory index is outside the configured range.")
    folder = Path(out).resolve() / f"path_{index:06d}"
    with exclusive(folder):
        identity = {"configuration_sha256": fingerprint, "trajectory_id": index,
                    "seed": cfg["seed"], "executable_sha256": sha(EXE)}
        if (folder / "IDENTITY.json").exists():
            if load(folder / "IDENTITY.json") != identity:
                raise ValueError("Parameters or executable changed. Use a new output folder.")
        elif (folder / "COMPLETE.json").exists() or any(folder.glob("path_*.bin")):
            raise ValueError("Missing identity for an existing trajectory.")
        if (folder / "COMPLETE.json").exists():
            verify_complete(folder)
            print(f"{index}: complete (verified existing output)", flush=True)
            return 0
        inputs = (folder / "CONFIG.json", folder / "geometry.txt", folder / "BUILD.json")
        repairing = (folder / "IDENTITY.json").exists() and (
            not all(p.is_file() for p in inputs)
            or sha(inputs[1]) != sha(geometry) or sha(inputs[2]) != sha(EXE.parent / "BUILD.json")
        )
        if repairing or not (folder / "IDENTITY.json").exists():
            if repairing and not inputs[1].is_file():
                # Old wrappers retried the engine with a missing geometry file (exit 2).
                attempts = folder / "ATTEMPTS.json"
                if attempts.exists() and not any(folder.glob("path_*.bin")):
                    history = load(attempts)
                    for attempt in history:
                        if attempt["exit_code"] == 2:
                            attempt["incomplete_setup"] = True
                    write_json(attempts, history)
            write_json(inputs[0], cfg)
            for source, dest in ((geometry, inputs[1]), (EXE.parent / "BUILD.json", inputs[2])):
                temp = dest.with_suffix(".tmp")
                shutil.copyfile(source, temp)
                os.replace(temp, dest)
            write_json(folder / "IDENTITY.json", identity)
        command = [str(EXE)]
        if cfg["rng"] == "rc1":
            command.append("--rc1-stream")
        for key, value in cfg["parameters"].items():
            if key == "tags":
                value = ",".join(map(str, value))
            command += ["--" + key.replace("_", "-"), str(value)]
        command += ["--seed", cfg["seed"], "--start", str(index), "--ntraj", "1", "--threads", "1",
                    "--geometry-file", str(folder / "geometry.txt"), "--compact-output",
                    "--out", str(folder / "events.csv"), "--max-steps", "2000000"]
        # No hidden inherited diagnostic switches or threading settings.
        env = {k: v for k, v in os.environ.items() if not k.startswith("SDE_")}
        env.update(SDE_CHECKPOINT_DIR=str(folder), SDE_COORD_SAMPLES=str(cfg["coordinate_samples"]),
                   SDE_CONTINUE_TO_EVENT="1", SDE_SLICE_SECONDS=str(slice_seconds),
                   OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        failures = 0
        # Retry budget persists across repeated invocations and Slurm continuations.
        history_path = folder / "ATTEMPTS.json"
        history = load(history_path) if history_path.exists() else []
        failures = sum(x["exit_code"] not in (0, 75) and not x.get("incomplete_setup") for x in history)
        if failures > retries:
            raise RuntimeError(f"{folder}: retry limit reached; inspect run.log.")
        for _ in range(max_slices):
            started = time.time()
            with (folder / "run.log").open("ab") as log:
                result = subprocess.run(command, env=env, stdout=log, stderr=subprocess.STDOUT)
            history.append({"started_epoch": started, "elapsed_seconds": time.time()-started,
                            "exit_code": result.returncode, "hostname": platform.node(),
                            "job_id": os.environ.get("SLURM_JOB_ID"), "command": command})
            write_json(history_path, history)
            if result.returncode == 75:
                print(f"{index}: checkpoint saved; continuing the same trajectory", flush=True)
                continue
            if result.returncode == 86:
                raise RuntimeError(f"{folder}: checkpoint mismatch/corruption; see run.log. No new seed was used.")
            if result.returncode != 0:
                failures += 1
                if failures > retries:
                    raise RuntimeError(f"{folder}: engine exit {result.returncode}; see run.log.")
                print(f"{index}: retrying after engine exit {result.returncode}", flush=True)
                continue
            with (folder / "events.csv").open(newline="") as f:
                events = list(csv.DictReader(f))
            if sorted(int(e["k"]) for e in events) != sorted(cfg["parameters"]["tags"]):
                raise ValueError("Missing or repeated subset outcome.")
            if any(e["event_cause"] not in VALID_CAUSES for e in events):
                raise RuntimeError(f"{folder}: unresolved numerical outcome; inspect events.csv.")
            files = ("events.csv", "events.csv.meta.json", "coordinates.jsonl",
                     "CONFIG.json", "geometry.txt", "BUILD.json")
            write_json(folder / "COMPLETE.json", {**identity, "artifacts": {n: sha(folder/n) for n in files},
                                                 "completed_epoch": time.time()})
            print(f"{index}: complete; events and coordinates saved", flush=True)
            return 0
        return 75


def summarize(out):
    folder = Path(out).resolve()
    groups, totals, identities = {}, [], set()
    intended = None
    for path in sorted(folder.glob("path_*")):
        if not (path / "COMPLETE.json").exists():
            continue
        receipt = verify_complete(path)
        if path.name != f"path_{receipt['trajectory_id']:06d}":
            raise ValueError("Trajectory directory does not match its recorded identity.")
        identities.add(receipt["configuration_sha256"])
        intended = load(path / "CONFIG.json")["trajectories"]
        with (path / "events.csv").open(newline="") as f:
            for e in csv.DictReader(f):
                groups.setdefault(int(e["k"]), []).append(e)
    for k, events in sorted(groups.items()):
        n = len(events)
        inward = sum(e["event_cause"] in ("inner", "shifted_inner") for e in events)
        if len(identities) != 1 or n > intended:
            raise ValueError("Output folder mixes configurations or has duplicated trajectories.")
        unresolved = intended-n
        def wilson(successes):
            p, z = successes/intended, 1.959963984540054
            center = (p+z*z/(2*intended))/(1+z*z/intended)
            half = z*math.sqrt(p*(1-p)/intended+z*z/(4*intended*intended))/(1+z*z/intended)
            return max(0., center-half), min(1., center+half)
        totals.append({"k": k, "intended_paths": intended, "completed_paths": n,
                       "unresolved_paths": unresolved, "inward_events": inward,
                       "contraction_fraction_lower": inward/intended,
                       "contraction_fraction_upper": (inward+unresolved)/intended,
                       "wilson95_envelope_lower": wilson(inward)[0],
                       "wilson95_envelope_upper": wilson(inward+unresolved)[1]})
    if not totals:
        raise RuntimeError("No completed results found.")
    with (folder / "summary.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(totals[0]))
        w.writeheader()
        w.writerows(totals)
    print("Saved", folder / "summary.csv")
    print(f"{len(next(iter(groups.values())))}/{intended} paths complete; unresolved outcomes remain in the bounds.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--version", action="version", version=VERSION)
    commands = p.add_subparsers(dest="command", required=True)
    b = commands.add_parser("build", help="Compile with GCC or Clang.")
    b.add_argument("--cc", default="gcc")
    r = commands.add_parser("run", help="Run all configured paths, or one selected index.")
    r.add_argument("config", type=Path)
    r.add_argument("output", type=Path)
    r.add_argument("--index", type=int)
    r.add_argument("--slice-seconds", type=float, default=300)
    r.add_argument("--max-slices", type=int, default=10000)
    r.add_argument("--retries", type=int, default=2)
    w = commands.add_parser("sweep", help="Run several configurations in separate output folders.")
    w.add_argument("output", type=Path)
    w.add_argument("configs", nargs="+", type=Path)
    s = commands.add_parser("summarize", help="Create contraction statistics from verified completed output.")
    s.add_argument("output", type=Path)
    aparser = commands.add_parser("analyze", help="Export probability curves and coordinate/shape tables.")
    aparser.add_argument("output", type=Path)
    aparser.add_argument("--points", type=int, default=101)
    aparser.add_argument("--geometry", action="store_true", help="Also process saved coordinate frames.")
    cluster = commands.add_parser("slurm", help="Submit independent trajectories with checkpoint continuation.")
    cluster.add_argument("config", type=Path)
    cluster.add_argument("output", type=Path)
    cluster.add_argument("--account", required=True)
    for name in ("partition", "qos", "constraint"):
        cluster.add_argument("--"+name)
    cluster.add_argument("--minutes", type=int, default=60)
    cluster.add_argument("--memory", default="1G")
    cluster.add_argument("--parallel", type=int, default=8)
    cluster.add_argument("--index", type=int, help="Submit only this trajectory index.")
    commands.add_parser("doctor", help="Show prerequisites without installing anything.")
    a = p.parse_args()
    if a.command == "doctor":
        print("Python:", platform.python_version(), "Platform:", platform.platform())
        print("GCC:", shutil.which("gcc") or "not found")
        print("Clang:", shutil.which("clang") or "not found")
        print("Executable:", str(EXE) if EXE.is_file() else "not built")
        print("Simulation and summary need no Python packages. MATLAB is optional, for figures.")
    elif a.command == "build":
        build(a.cc)
    elif a.command == "summarize":
        summarize(a.output)
    elif a.command == "analyze":
        from analysis import analyze
        analyze(a.output, a.points, a.geometry)
    elif a.command == "slurm":
        from cluster import submit
        submit(a)
    elif a.command == "sweep":
        if len({c.stem for c in a.configs}) != len(a.configs):
            p.error("Sweep configuration filenames must have different stems.")
        for config in a.configs:
            cfg, _, _ = configuration(config)
            for i in range(cfg["trajectories"]):
                if run_one(config, a.output/config.stem, i, 300, 10000, 2) != 0:
                    return 75
    else:
        if a.slice_seconds <= 0 or a.max_slices < 1 or a.retries < 0:
            p.error("Slice duration and count must be positive; retries must be nonnegative.")
        cfg, _, _ = configuration(a.config)
        indices = range(cfg["trajectories"]) if a.index is None else [a.index]
        status = 0
        for i in indices:
            status = max(status, run_one(a.config, a.output, i, a.slice_seconds, a.max_slices, a.retries))
        return status
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
        print("ERROR:", exc, file=sys.stderr)
        sys.exit(1)
