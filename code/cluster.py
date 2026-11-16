"""Slurm submission and same-index continuation; no Alliance-specific paths or modules."""
import argparse
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import time
import cpc


def sbatch_command(spec, spec_path, indices):
    opts = spec["scheduler"]
    cmd = ["sbatch", "--parsable", "--requeue", "--job-name=cpc-path", "--cpus-per-task=1",
           "--time="+str(opts["minutes"]), "--mem="+opts["memory"],
           "--array="+indices, "--chdir="+spec["package"],
           "--output="+str(Path(spec["output"])/"slurm"/"%A_%a.out")]
    for name in ("account", "partition", "qos", "constraint"):
        if opts.get(name):
            cmd.append("--"+name+"="+opts[name])
    worker = [spec["python"], str(Path(spec["package"])/"cluster.py"), "worker", str(spec_path)]
    return cmd+["--wrap="+shlex.join(worker)]


def submit_command(spec, spec_path, indices):
    result = subprocess.run(sbatch_command(spec, spec_path, indices), check=True, capture_output=True, text=True)
    job = result.stdout.strip().split(";")[0]
    if not job.isdigit():
        raise RuntimeError("sbatch response unclear: inspect squeue before submitting again: "+result.stdout)
    # One receipt per submission, so independent array tasks never overwrite a shared ledger.
    cpc.write_json(Path(spec["output"])/"slurm"/f"submission_{job}.json",
                   {"job_id": job, "indices": indices, "epoch": time.time(), "specification": str(spec_path)})
    print("Slurm job recorded:", job, "indices:", indices, flush=True)
    return job


def submit(args):
    if os.name == "nt" or not shutil.which("sbatch"):
        raise RuntimeError("Run the slurm command on a Linux machine with Slurm; use run/sweep locally.")
    cfg, _, fingerprint = cpc.configuration(args.config)
    if not cpc.EXE.is_file():
        raise RuntimeError("Build on this cluster first: python3 code/cpc.py build")
    if args.minutes < 5 or args.parallel < 1:
        raise ValueError("Use at least 5 minutes per allocation and parallel>=1.")
    if args.index is not None and not 0 <= args.index < cfg["trajectories"]:
        raise ValueError("Trajectory index outside the configured range.")
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    (out/"slurm").mkdir(exist_ok=True)
    spec = {"config": str(args.config.resolve()), "output": str(out), "package": str(cpc.HERE),
            "python": sys.executable, "configuration_sha256": fingerprint,
            "executable_sha256": cpc.sha(cpc.EXE), "scheduler": {
                key: getattr(args, key) for key in ("account", "partition", "qos", "constraint", "minutes", "memory", "parallel")}}
    # Immutable content-addressed specifications preserve options during continuation.
    import hashlib
    name = hashlib.sha256(json.dumps(spec, sort_keys=True).encode()).hexdigest()[:20]
    spec_path = out/"slurm"/("settings_"+name+".json")
    with cpc.exclusive(out/"slurm"):
        if not spec_path.exists():
            cpc.write_json(spec_path, spec)
        indices = str(args.index) if args.index is not None else f"0-{cfg['trajectories']-1}%{args.parallel}"
        submit_command(spec, spec_path, indices)


def worker(spec_path):
    spec = cpc.load(spec_path)
    _, _, fingerprint = cpc.configuration(spec["config"])
    if fingerprint != spec["configuration_sha256"] or cpc.sha(cpc.EXE) != spec["executable_sha256"]:
        raise ValueError("Input or executable changed after submission.")
    index = int(os.environ["SLURM_ARRAY_TASK_ID"])
    # Reserve time for a checkpoint and one continuation submission.
    seconds = spec["scheduler"]["minutes"]*60-120
    status = cpc.run_one(spec["config"], spec["output"], index, seconds, 1, 2)
    if status == 75:
        # Requeue this array task: retain its original resources and array concurrency limit.
        # The scheduler may terminate this process immediately after accepting the request.
        job = os.environ["SLURM_ARRAY_JOB_ID"]+"_"+str(index)
        print("Checkpoint saved; requesting continuation of Slurm task", job, flush=True)
        subprocess.run(["scontrol", "requeue", job], check=True)
        return 0
    return status


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["worker"])
    parser.add_argument("spec", type=Path)
    args = parser.parse_args()
    try:
        sys.exit(worker(args.spec))
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
        print("Slurm worker stopped:", exc, file=sys.stderr)
        sys.exit(1)
