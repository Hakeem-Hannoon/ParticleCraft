"""Build and exercise the release locally; optionally run the 512-path analytic check."""
import argparse
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import time
import cpc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cc", default="gcc")
    parser.add_argument("--reference", action="store_true")
    parser.add_argument("--report-dir", type=Path, default=cpc.HERE.parent/"results/validation")
    args = parser.parse_args()
    destination = args.report_dir.resolve()
    destination.mkdir(parents=True, exist_ok=True)
    report = {"release": cpc.VERSION, "platform": platform.platform(),
              "python": platform.python_version(), "checks": []}
    with tempfile.TemporaryDirectory(prefix="cpc check ") as tmp:
        root = Path(tmp)
        commands = [["cpc.py", "doctor"], ["cpc.py", "build", "--cc", args.cc],
                    ["-m", "unittest", "-v", "test_package", "test_release"],
                    ["cpc.py", "run", str(cpc.INPUTS/"cloud6.json"), str(root/"cloud6")],
                    ["cpc.py", "run", str(cpc.INPUTS/"cloud6.json"), str(root/"cloud6"), "--index", "0"],
                    ["cpc.py", "summarize", str(root/"cloud6")],
                    ["cpc.py", "analyze", str(root/"cloud6"), "--geometry"],
                    ["cpc.py", "run", str(cpc.INPUTS/"cloud50.json"), str(root/"cloud50")],
                    ["cpc.py", "sweep", str(root/"sweep"), str(cpc.INPUTS/"cloud6.json"), str(cpc.INPUTS/"cloud50.json")]]
        if args.reference:
            commands.append(["verify_reference.py", "--output", str(root/"reference")])
        with (destination/"LOCAL_CHECK.log").open("w", encoding="utf-8") as log:
            for command in commands:
                print("Checking:", " ".join(command), flush=True)
                started = time.perf_counter()
                result = subprocess.run([sys.executable]+command, cwd=cpc.HERE,
                                        capture_output=True, text=True)
                log.write("\nCOMMAND: "+json.dumps(command)+"\n"+result.stdout+result.stderr)
                log.flush()
                report["checks"].append({"command": command, "exit_code": result.returncode,
                                         "elapsed_seconds": time.perf_counter()-started})
                report["passed"] = all(c["exit_code"] == 0 for c in report["checks"])
                cpc.write_json(destination/"LOCAL_CHECK.json", report)
                if result.returncode:
                    print(result.stdout+result.stderr)
                    raise SystemExit(result.returncode)
            if args.reference:
                cpc.write_json(destination/"REFERENCE_CHECK.json", cpc.load(root/"reference/REFERENCE_CHECK.json"))
    print("ALL LOCAL CHECKS PASSED. Reports:", destination)


if __name__ == "__main__":
    main()
