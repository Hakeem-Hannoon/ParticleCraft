# Run the examples in CPC_v04

For reproduction routes, expected results and what to retain, start with [REPRODUCIBILITY.md](REPRODUCIBILITY.md).

Run commands in the program folder, `code/`. Windows uses `python`; on Linux use `python3` where appropriate. The model and numerical controls are documented in [DETAILS.md](DETAILS.md), statistical outputs in [ANALYSIS.md](ANALYSIS.md), and the correspondence with the manuscript in [PAPER_MAP.md](PAPER_MAP.md).

## Requirements

Use Python 3.10 or newer and GCC with C99 support. The Python programs use only the standard library. On Windows, a MinGW-w64 GCC installation must provide `gcc` on PATH; on Linux, use the site's compiler or system GCC. The installation check reports the detected compiler. MATLAB is required for the supplied figures and was tested with R2025b. Simulation and CSV analysis run independently of MATLAB.

```text
python cpc.py doctor
```

This reports prerequisites. Install any missing tools using their normal installers or the cluster's environment. The package does not alter the machine's software installation.

If GCC is outside PATH, use `python check_installation.py --reference --cc "full/path/to/gcc"`. For compilation alone, use `python cpc.py build --cc "full/path/to/gcc"`.

## 1. Installation, restart and Brownian reference checks

```text
python check_installation.py --reference
```

This compiles the C source, runs 12 automated tests, runs short N=6 and N=50 examples, checks repeated execution and parameter sweeps, and compares 512 free-Brownian pair paths with the exact spread moments in equations (5.5)-(5.6). The reference comparison uses the stated five-standard-error limits. The automated tests include exact same-build continuation, completed-file checksums, probability counts and shape calculations.

Successful completion ends with `ALL LOCAL CHECKS PASSED`. Read `../results/validation/LOCAL_CHECK.json`, `../results/validation/LOCAL_CHECK.log` and `../results/validation/REFERENCE_CHECK.json`. The temporary test trajectories are removed by the checker; these reports are retained. To retain a separate copy of the 512 reference paths, run `python verify_reference.py` after the checker. Those paths and their report are saved under `../results/reference`.

The Slurm tests in this local command use simulated scheduler responses. A live scheduler is needed to test actual queue admission and requeue permissions.

## 2. Run and inspect one trajectory, or eight trajectories (Table 3)

After the installation check has built the executable:

```text
python cpc.py run ../outputs/example-results/inputs/cloud6.json ../results/cloud6 --index 0
python cpc.py summarize ../results/cloud6
python cpc.py analyze ../results/cloud6 --geometry
```

The first command computes trajectory index zero of the eight-path configuration. The summary retains eight as the intended ensemble size and reports the other seven outcomes as unfinished. To complete all eight paths:

```text
python cpc.py run ../outputs/example-results/inputs/cloud6.json ../results/cloud6
python cpc.py summarize ../results/cloud6
python cpc.py analyze ../results/cloud6 --geometry
```

The completed first path is verified and reused. Parameters are N=6, d=3, kappa=5.6, T=0.02, M=8, as in equation (5.1). `../results/cloud6/path_000000/` contains events, coordinates, parameters, compiler information and result checksums. Ensemble tables are `summary.csv`, `analysis/probabilities.csv` and `analysis/geometry.csv`. Their columns are defined in ANALYSIS.md.

## 3. Recompute the probability and geometry examples (Figure 18)

After the installation check:

```text
python run_paper_examples.py
```

Alternatively, build first with `python cpc.py build` when omitting the checker. The example command computes 256 two-particle trajectories at each kappa=0,4,6 and one six-particle geometry trajectory: 769 physical trajectories in total. It calculates the summary and analysis tables, verifies completion, and writes two standalone MATLAB scripts from the new results.

In MATLAB, change the current folder to `../results/paper_figures`, then run:

```matlab
make_first_passage
make_geometry
```

The first script solves the backward equation in (2.56)-(2.57), checks its spatial/time-grid refinement, and plots the simulation fractions against U_a and U_b. It saves `acceptance_first_passage.pdf` and `.png`, `reference_predictions.json` and `pde_validation.json`. The second calculates the designated-subset tensor and principal axes from saved coordinates, plots both the configurations and normalized spreads, and saves `acceptance_geometry.pdf` and `.png` and `geometry_values.csv`. Together these are the panels of Figure 18.

The generated scripts embed the selected observations and contain the mathematical calculations. Each can be copied alone into an empty folder and run with standard MATLAB. `FIGURE_INPUTS.json` records the input-file checksums. The two scripts under `matlab/` already embed the supplied Fir observations; use the generated scripts to display newly computed observations.

For the supplied Fir sample, the final inward fractions are 27/256, 141/256 and 191/256 at kappa=0,4,6. The corresponding PDE values are approximately 0.11975, 0.53556 and 0.74318. Other builds can produce different individual outcomes; use the displayed sampling intervals and the numerical-refinement discussion to assess agreement. The installation checker applies explicit pass criteria; these example figures support inspection of the probability and geometry calculations.

## 4. Reproduce Figure 18 directly from supplied results

```text
python prepare_sample.py --verify-only
python make_figures.py ../outputs/example-results/results --output ../results/figures
```

The first command verifies the supplied manifest and all 7,732 result files without copying or changing them. The second verifies the completed example outputs against the supplied parameter identities. In MATLAB, change to `../results/figures` and run `make_first_passage` and `make_geometry`. This route tests data verification, analysis and plotting using the saved sample; Section 3 above also executes fresh simulations.

The sample contains 769 scientific example trajectories and two short matched restart-test copies. The 771 completion records count both of those copies. Paper Table 4 records the historical Fir execution times, which naturally differ from execution times on a reader's machine.

## 5. Independent trajectories on Slurm (Section 5.4)

Copy the source folder to a Linux cluster. Load its GCC and Python environment, substitute an actual Slurm account, and run:

```bash
python3 cpc.py build
python3 cpc.py slurm ../outputs/example-results/inputs/cloud6.json ../results/cloud6 --account YOUR_ACCOUNT --parallel 8
squeue -u "$USER"
```

Each task uses one CPU; the array permits up to eight concurrent trajectories. Optional arguments include `--minutes 60`, `--memory 1G`, `--partition NAME`, `--qos NAME` and `--constraint NAME`. Submission records are stored in the output folder's `slurm` subdirectory. Jobs run independently of the submitting terminal.

An unfinished task writes a checkpoint and requests requeue of the same array index. The scheduler must allow this. Engine errors have a persistent retry limit of two; incompatible or corrupt states are reported for inspection. When a task has stopped, inspect its log and submission record before resubmitting that index with `--index INDEX` and the same configuration and output folder. Preserve the executable and parameters while jobs use them.

Run `summarize` and `analyze` with the same output folder as in Section 2. For the Figure 18 examples, submit each JSON file under `../outputs/example-results/inputs` to its own output folder (`../results/paper/pair_k0`, `pair_k4`, `pair_k6`, `geometry`). The concurrency limits add across separate arrays. After all four configurations complete, run `python3 make_figures.py ../results/paper --output ../results/paper_figures` and run the generated scripts in MATLAB.

Use the site's normal file-transfer service to copy completed output directories for local analysis. Preserve their structure and receipt files. The analysis commands verify completed-result checksums before using them.

The live Fir evidence documents a single-index wrapper using the public worker and cross-node continuation. Public submission-command construction and resource options are covered by automated tests. See [VALIDATION.md](VALIDATION.md) for the exact scope and the retained evidence.

## Changing scientific parameters

Copy an input JSON file, adjust its documented parameters and geometry, and choose a new output folder. Use distinct seeds for independent ensembles; retain a seed and trajectory index for deliberately matched numerical comparisons. Compare numerical resolution and force radius as described in Section 2 of the paper. `make_figures.py` is specialized to the four supplied paper examples and checks their parameter identities. General simulations can be analyzed with `cpc.py analyze`; their plots should use reference equations appropriate to those settings.

## Slurm job details


On a cluster, each path runs as its own small job on one CPU, so hundreds can run at once. If a path needs more time than one job allows, it saves its progress, puts itself back in the queue, and continues where it stopped, possibly on a different machine. The commands use Slurm, the scheduler on most academic clusters.

**1. Set up once.** Copy the repository to the cluster (`git clone` or `rsync`), then on the login node:

```bash
module load StdEnv/2023 gcc python/3.11.5     # as used on Fir; module names differ per cluster
cd code
python3 cpc.py build                          # compile on the cluster itself
python3 check_installation.py --reference     # optional
```

**2. Submit and monitor.**

```bash
python3 cpc.py slurm ../outputs/example-results/inputs/cloud6.json ../results/cloud6 --account ACCOUNT --parallel 8
squeue -u "$USER"                             # jobs waiting or running
tail ../results/cloud6/slurm/*.out               # one log per path
```

Options: `--minutes` per job (default 60), `--memory` (default `1G`), `--parallel` paths at once (default 8), `--partition`, `--qos`, `--constraint`.

**3. Collect.** When `squeue` shows nothing left, collect the results. This needs only Python, so run it on the cluster or after copying `../results/cloud6/` to your computer. Both commands first check that no result file is missing or damaged.

```bash
python3 cpc.py summarize ../results/cloud6
python3 cpc.py analyze ../results/cloud6 --geometry
```

**Paper examples on the cluster.** Submit each example separately. Each gets its own `--parallel` limit.

```bash
for name in pair_k0 pair_k4 pair_k6 geometry; do
  python3 cpc.py slurm ../outputs/example-results/inputs/$name.json ../results/paper/$name --account ACCOUNT --parallel 8
done
python3 make_figures.py ../results/paper --output ../results/paper_figures  # once all four are done
```

**The generated job.** You don't write a job script. `cpc.py slurm` records your inputs and settings in `../results/RUN/slurm/settings_HASH.json`, then [`cluster.py`](../code/cluster.py) submits this for you:

```bash
sbatch --parsable --requeue --job-name=cpc-path --cpus-per-task=1 --time=60 --mem=1G \
       --array=0-7%8 --chdir=…/code --output=…/results/cloud6/slurm/%A_%a.out --account=ACCOUNT \
       --wrap="python3 …/code/cluster.py worker …/results/cloud6/slurm/settings_HASH.json"
```

Each path's job then does this:

```mermaid
sequenceDiagram
    participant L as Login node
    participant S as Slurm
    participant T as Job for path i (1 CPU)
    participant R as ../results/RUN/
    L->>R: settings_HASH.json (inputs and settings)
    L->>S: submit M paths, at most P at once
    S->>T: start path i
    T->>T: stop if the inputs or the program changed
    loop until path i finishes
        T->>R: simulate, save progress every 60 s
        opt 2 minutes left in the job
            T->>R: save progress and stop
            T->>S: put path i back in the queue (scontrol requeue)
            S->>T: restart path i on any machine, from saved progress
        end
    end
    T->>R: events.csv, coordinates.jsonl, COMPLETE.json
```

Putting a job back in the queue needs the cluster's permission. If a path stops anyway, read its log and resubmit the same command with `--index i`; it continues from its saved progress.

This was tested on the Fir cluster, using the same worker code from a one-off job script. A path was stopped on one machine, resumed on another, and finished with exactly the same result as an uninterrupted run. The records are in [`Fir telemetry`](../outputs/validation/fir/telemetry/TELEMETRY.md).

The checker defaults to repository-root `results/validation/`; use `--report-dir DIR` to select another report folder. Figure preparation writes to repository-root `results/figures/` by default; `--output DIR` selects a separate destination. No supplied inputs are changed.
