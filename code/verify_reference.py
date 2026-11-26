"""Small analytic check: free Brownian pair, mean and variance of its final spread."""
import argparse
import contextlib
import csv
import io
import math
from pathlib import Path
import statistics
import cpc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=cpc.HERE.parent/"results/reference")
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    geometry = out/"pair.txt"
    geometry.write_text("-1 0 0\n1 0 0\n", encoding="utf-8")
    cfg = cpc.load(cpc.INPUTS/"cloud6.json")
    cfg.update(rng="rc1", geometry="pair.txt", seed="20261101001", trajectories=512, coordinate_samples=2)
    cfg["parameters"].update(n=2, d=3, kappa=0, denominator=2, T=.05, a=1e-8, b=100,
                             hmax=.01, level=1, boundary_eta=0, crossing="endpoint",
                             tag_boundaries="single", tags=[2])
    config = out/"reference.json"
    cpc.write_json(config, cfg)
    for i in range(cfg["trajectories"]):
        with contextlib.redirect_stdout(io.StringIO()):
            status = cpc.run_one(config, out/"paths", i, 300, 1, 0)
        if status:
            raise RuntimeError("Short reference example did not complete.")
        if (i+1) % 128 == 0:
            print(f"Reference: {i+1}/{cfg['trajectories']} paths", flush=True)
    spreads = []
    for folder in sorted((out/"paths").glob("path_*")):
        cpc.verify_complete(folder)
        with (folder/"events.csv").open() as f:
            event, = list(csv.DictReader(f))
        if event["event_cause"] != "horizon":
            raise RuntimeError("A reference path reached an observation level; free-space moment test is inapplicable.")
        spreads.append(float(event["Rend"]))
    M, d, T, R0 = len(spreads), 3, .05, 1.
    # At kappa=0, R(T)/T is noncentral chi-square with d degrees of freedom
    # and noncentrality R0/T. Hence E[R]=R0+d*T; Var[R]=4*R0*T+2*d*T^2.
    mean_exact, var_exact = R0+d*T, 4*R0*T+2*d*T*T
    mean, var = statistics.mean(spreads), statistics.variance(spreads)
    fourth = 3*var_exact**2+48*d*T**4+192*R0*T**3
    mean_se = math.sqrt(var_exact/M)
    var_se = math.sqrt((fourth-(M-3)/(M-1)*var_exact**2)/M)
    report = {"release": cpc.VERSION, "M": M, "d": d, "T": T, "R0": R0,
              "mean": mean, "exact_mean": mean_exact, "variance": var, "exact_variance": var_exact,
              "mean_standard_errors": (mean-mean_exact)/mean_se,
              "variance_standard_errors": (var-var_exact)/var_se,
              "threshold_standard_errors": 5,
              "passed": abs(mean-mean_exact) <= 5*mean_se and abs(var-var_exact) <= 5*var_se,
              "build": cpc.load(cpc.EXE.parent/"BUILD.json"), "config": cfg}
    cpc.write_json(out/"REFERENCE_CHECK.json", report)
    print(f"Mean: {mean:.8f}; theory: {mean_exact:.8f}; variance: {var:.8f}; theory: {var_exact:.8f}")
    if not report["passed"]:
        raise RuntimeError("Reference moments differ by more than five theoretical standard errors.")
    print("REFERENCE CHECK PASSED", flush=True)


if __name__ == "__main__":
    main()
