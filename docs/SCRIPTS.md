# Scripts and output files

Start with [reproducibility](REPRODUCIBILITY.md) for the supported workflows. Paths below are relative to the repository root; new runs, figures and reports default to repository-root `results/`. Per-trajectory paths are relative to the chosen run directory.

## Script responsibilities

| Script or source | Responsibility |
| --- | --- |
| [`cpc.py`](../code/cpc.py) | Main interface: `doctor`, `build`, `run`, `sweep`, `summarize`, `analyze`, and `slurm`. Validates inputs, identifies builds and paths, manages continuation, and checks completed outputs. |
| [`src/sde_large.c`](../code/src/sde_large.c) | Tagged-subset driver and integration loop. Includes `sde20.c` when compiled; observes multiple designated subsets during one particle trajectory. |
| [`src/sde20.c`](../code/src/sde20.c) | Pair forces, spread, random increments, adaptive bounds, Brownian subdivision and numerical stepping utilities. |
| [`src/checkpoint.h`](../code/src/checkpoint.h), [`src/coordinates.h`](../code/src/coordinates.h) | Save/restore numerical and random state; record coordinate observations and preserve their committed prefix during continuation. |
| [`cluster.py`](../code/cluster.py) | Constructs Slurm submissions and runs workers. Distributes independent trajectories, one CPU per path, with same-index continuation when the scheduler permits requeue. |
| [`analysis.py`](../code/analysis.py) | Verifies receipts, estimates inward/outward probabilities and survival, and computes subset tensors/eigenvalues from saved coordinates. Called through `cpc.py analyze`. |
| [`run_paper_examples.py`](../code/run_paper_examples.py) | Orchestrates the four example configurations, summaries, analysis and figure preparation. |
| [`make_figures.py`](../code/make_figures.py) | Checks the specific paper-example identities and completion receipts, then embeds observations into standalone MATLAB scripts. Uses the `.txt` MATLAB templates and records input hashes in `FIGURE_INPUTS.json`. `--output DIR` selects a separate destination; the default is repository-root `results/figures/`. Input directories are not modified. |
| [`prepare_sample.py`](../code/prepare_sample.py) | Verifies the supplied results without copying by default; `--output DIR` explicitly requests a verified working copy. Allows analysis and figure preparation without a compiler. |
| [`check_installation.py`](../code/check_installation.py) | Builds and runs the existing tests, example runs, repeated execution, analysis and sweep; optionally runs the analytic reference check. |
| [`verify_reference.py`](../code/verify_reference.py) | Checks the sample mean and variance of spread for 512 Brownian pairs against exact moments, using five-standard-error limits. |
| [`test_package.py`](../code/test_package.py), [`test_release.py`](../code/test_release.py) | Regression coverage for continuation, file integrity, input handling, statistics, geometry, and simulated Slurm responses. |
| [`make_first_passage.m`](../code/matlab/make_first_passage.m), [`make_geometry.m`](../code/matlab/make_geometry.m) | The supplied standalone Figure 17 calculations and plots. Newly generated equivalents use newly computed observations. |
| [`test_make_figures.py`](../code/test_make_figures.py) | Tests separate figure destinations, unchanged inputs, input/evidence overlap protection, and rejection of corrupted results. |
| [`test_prepare_sample.py`](../code/test_prepare_sample.py) | Eleven compiler-independent tests for copying, repeat execution, checksum failures, missing files, source/destination overlap, and overwrite/path protection. Run `python3 -m unittest discover -s code -p 'test_prepare_sample.py' -v` from the repository root. |
| [`verify_release.py`](../code/verify_release.py) | Checks the distributed files against `docs/FILE_MANIFEST.json`. Run from the repository root as `python3 code/verify_release.py`. |


The [example figure inventory](../README.md#example-figures) describes the two included plotting scripts.

All runnable example inputs are shared under [`code/examples/`](../code/examples/); recorded inputs under `data/examples/inputs/` are retained as historical evidence. `cpc.INPUTS` resolves `code/examples/` relative to `cpc.py`.

## MATLAB templates and standalone scripts

[`figure_templates/pde_tail.txt`](../code/figure_templates/pde_tail.txt) and [`figure_templates/geometry_template.txt`](../code/figure_templates/geometry_template.txt) contain MATLAB source used by `make_figures.py`. The `.txt` extension does not make them disposable: they provide the PDE calculations, geometry analysis, and plotting code for generated scripts with supplied or fresh observations.

The two `.m` scripts in `code/matlab/` already embed the supplied observations and run directly in MATLAB. They are convenient standalone examples, while the templates generate equivalents for other completed example runs. Both forms belonged to the original Program Library.

## Outputs and provenance

| Output | Meaning |
| --- | --- |
| `code/build/BUILD.json` | Compiler, source and executable identity for the current build. |
| `path_*/events.csv` | First recorded event and cost information for monitored subsets. Count trajectory cost once using its `cost_primary=1` row. |
| `path_*/coordinates.jsonl` | Initial, requested-time, contraction-stage, event and terminal coordinate snapshots. Times are accepted numerical states, not interpolated exact boundary hits. |
| `path_*/COMPLETE.json` | Receipt and hashes used to verify completed results. |
| `path_*/ATTEMPTS.json` | Operational execution attempts; their times must not be added again to cumulative scientific trajectory time. |
| `summary.csv` | Terminal outcome counts, unfinished paths and Wilson interval envelopes. |
| `analysis/probabilities.csv`, `analysis/geometry.csv` | Time-dependent fractions/bounds and per-path subset shape measurements. |
| `analysis/PROVENANCE.json` | Analysis identity and receipts used to derive its tables. |

See [parameter and file definitions](DETAILS.md) and [statistical definitions](ANALYSIS.md) for exact conventions. Slurm setup and continuation commands are in the [run guide](RUN_GUIDE.md#5-independent-trajectories-on-slurm-section-54).
