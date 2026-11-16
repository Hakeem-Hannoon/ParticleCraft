# Brownian particle solver - 0.2.0-rc1

Portable source release candidate for the CPC paper. The C numerical source is
unchanged from the source used for the paper's particle calculations. A small
Python interface builds it, runs independent trajectories, resumes saved states,
and exports statistics. No Alliance account or MATLAB installation is needed for
simulation and CSV analysis. Public-release licensing and the final citation
remain author decisions; see RELEASE_STATUS.md.

## Requirements

- Python 3.10 or newer; Python standard library only.
- GCC with C99 support. GCC 8.3 on Windows and GCC 13.3 on Ubuntu are tested.
- On Windows, install Python and a MinGW-w64 GCC distribution and make `python`
  and `gcc` available in the terminal. On Linux, use the system Python/GCC packages.
- MATLAB is optional for `inspect_trajectory.m`.

`python cpc.py doctor` reports available tools. It does not install software.
If GCC is outside PATH: `python cpc.py build --cc "full/path/to/gcc"`.
Clang can be selected with `--cc clang`; it and MSVC are not tested configurations.

## Build, run, read

Open a terminal in this folder. On Linux use `python3` in place of `python`.

```text
python cpc.py build
python cpc.py run examples/cloud6.json results/cloud6
python cpc.py summarize results/cloud6
python cpc.py analyze results/cloud6 --geometry
```

The first example runs eight trajectories with N=6, d=3 and T=0.02. It is a short
installation demonstration. `examples/cloud50.json` runs one short N=50 trajectory;
`examples/cloud6_T2.json` runs 32 six-particle trajectories to T=2 and costs more.
The observation time T is simulated time; execution duration depends on the path.

Results are stored in `results/cloud6/path_000000`, etc. `summary.csv` contains
contraction fractions and sampling intervals. `analysis/probabilities.csv`
contains inward/outward probability curves and survival fractions;
`analysis/geometry.csv` contains the spread and shape tensor at saved times.
CSV files open in Excel, MATLAB and ordinary analysis programs.

## Single trajectories, repeats and sweeps

```text
python cpc.py run examples/cloud6.json results/cloud6 --index 0
python cpc.py sweep results/sweep examples/cloud6.json examples/cloud50.json
```

Indices start at zero. Repeating a run verifies completed files and resumes
unfinished trajectories with the same seed and index. Use the same executable
and parameters for a restart. Rebuilds or parameter changes require a new output
folder. Preserve an existing build while its calculations are running.

The sweep runs configurations sequentially. Each trajectory uses one CPU core.
Copy and edit a JSON example to change parameters. Use different seeds for
independent ensembles. Keep the same seed and trajectory index for deliberately
matched numerical comparisons. Subsets consist of the first k particle labels;
reorder the geometry file to select other designated particles.

## Check this installation

```text
python check_installation.py
python verify_reference.py
```

The first command builds the code and checks restart equality, result integrity,
analysis, single runs and sweeps. Its examples use a temporary output directory.
The second simulates 512 free Brownian pairs and compares the mean and variance
of their spread with exact expressions. These are small local checks; the paper's
larger accuracy studies are separate. `python check_installation.py --reference`
runs both checks and retains a combined report in `validation/`.

## Slurm

Copy this source folder to a Linux cluster. Make Python and GCC available using
that site's environment, then build there. Submit from this folder:

```bash
python3 cpc.py build
python3 cpc.py slurm examples/cloud6.json results/cloud6 --account YOUR_ACCOUNT --parallel 8
```

Optional controls are `--partition NAME`, `--qos NAME`, `--constraint NAME`,
`--minutes 60`, `--memory 1G`, and `--index 0`. Each array task runs one trajectory.
`--parallel` limits simultaneous tasks in that array. Use distinct output folders
for separate configurations. Scheduler settings and submission receipts are saved
under `results/cloud6/slurm`.

A task saves its state before its allocation ends, then requests
`scontrol requeue` for the same array index. Its resource settings and array limit
are retained. This requires the site's permission to requeue one's own jobs.
When requeue is denied, the saved checkpoint remains available: inspect the log,
confirm the task is inactive, and repeat the submission with `--index INDEX`.
The same procedure applies after an unexpected job kill. Engine failures have a
persistent retry limit of two; incompatible/corrupt checkpoints stop for inspection.

```bash
squeue -u "$USER"
python3 cpc.py summarize results/cloud6
```

Submitted jobs run independently of the submitting computer. Read statistics
while jobs run: only completed, checksum-verified trajectories are included, and
unfinished outcomes remain in the intended denominator. Avoid rebuilding the
executable or editing its input while jobs use it.

The Slurm command and continuation logic have automated simulated-scheduler tests.
A live Slurm acceptance test remains to be performed before public distribution.

## Output and analysis

| File | Meaning |
|---|---|
| `events.csv` | One outcome per monitored subset, event time and integration cost. |
| `coordinates.jsonl` | Particle coordinates at saved numerical states. |
| `COMPLETE.json` | Completed trajectory identity and required artifact checksums. |
| `ATTEMPTS.json` | Attempt times, exit codes, hostnames and Slurm job IDs. |
| `CONFIG.json`, `geometry.txt`, `BUILD.json` | Parameters, initial coordinates, compiler and source hashes. |
| `summary.csv` | Final contraction fractions/bounds and Wilson interval envelopes. |
| `analysis/probabilities.csv` | Time-dependent inward/outward fractions and survival bounds. |
| `analysis/geometry.csv` | Spread, Q, eigenvalues, fractions and exact source file/line. |

`analyze --geometry` restricts each subset to times at or before its own recorded
stopping time. It removes repeated observations of the same numerical state.
The probability output grid does not alter the integration step or coordinate
sampling. See DETAILS.md and ANALYSIS.md for definitions and interpretation.

The standalone MATLAB script `inspect_trajectory.m` runs with an embedded example.
To inspect saved coordinates, set `coordinatesFile` near its top. This optional
viewer displays the supplied coordinate history; use the recorded event time
when interpreting a subset after its first observation event.

See VALIDATION.md for tested configurations and RELEASE_STATUS.md for remaining
publication tasks. The numbered manuscript and its figure data are maintained
separately from this small source release.
