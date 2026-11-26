# Source and paper examples

In CPC_v06f the portable examples are Figure 17, “Reproducible examples”, and the execution diagram is Figure 16. The probability and geometry commands are in Section 5.2 and the Fir test is in Section 5.3. Release rc2 reproduces the rc1 paper streams through the explicit `rng` setting.

## Historical CPC_v04 cross-reference

All section, equation, figure and table numbers in the historical mapping below refer to **CPC_v04**. The source files implement the solver described in Section 2. The supplied input files reproduce the short installation examples and Figure 18 in Section 5. The larger statistical ensembles in Sections 3 and 4 use separate input designs and results.

## Numerical implementation

| Files | What they implement | CPC_v04 reference |
|---|---|---|
| [src/sde20.c](../code/src/sde20.c), [src/sde_large.c](../code/src/sde_large.c) | Particle motion in free space, independent Brownian increments, and pair forces. `sde_large.c` includes `sde20.c` when compiled. | Particle equations (1.1); drift (2.32); Sections 2.2 and 2.4. |
| [src/sde20.c](../code/src/sde20.c): `kernel_denominator`, `forces` | The localized force modification selected by `interaction="capped"`; `"softened"` selects the comparison kernel. | Localized kernel (2.19); comparison kernel (2.23); Section 2.3. |
| [src/sde_large.c](../code/src/sde_large.c): `close_simulate`; [src/sde20.c](../code/src/sde20.c): `step_bound`, `brown_refine` | Stochastic Heun integration; bounds on each time step; dyadic subdivision retaining the same Brownian increment. | Heun formula (2.33), refinement level (2.38), step bounds (2.39), (2.42), and Brownian subdivision (2.46); Section 2.4. |
| [src/sde_large.c](../code/src/sde_large.c): `close_boundary_step`, `close_event`, `tag_config`; [src/sde20.c](../code/src/sde20.c): `crossing_limits` | Boundary-step refinement, shifted inward/outward detection, and subset observation levels. `boundary_eta` controls the step; `boundary_factor` sets the detector coefficient. | Subset levels (2.9), boundary-step bound (2.41), shifted tests (2.52), and chosen coefficient (2.54); Sections 2.4–2.5. |
| [src/checkpoint.h](../code/src/checkpoint.h), [src/coordinates.h](../code/src/coordinates.h), [cpc.py](../code/cpc.py) | Save particle positions, Brownian state, integration state and the committed coordinate-file prefix; verify completed files and continue unfinished trajectories. | Sections 2.8, 5.1 and 5.4. Continuation requires the same executable and compatible checkpoint format. |
| [src/sde20.c](../code/src/sde20.c): `spread`; [src/sde_large.c](../code/src/sde_large.c): `tag_config`; [src/coordinates.h](../code/src/coordinates.h) | Observe the whole set and designated subsets consisting of the first `k` particle labels; save their event outcomes and particle coordinates. | Whole-set spread (1.3), subset spread (2.7), and observation levels (2.9); Sections 2.1 and 5.1. |
| [analysis.py](../code/analysis.py): `shape`, `analyze` | Calculate spread, shape tensor, eigenvalues and eigenvalue fractions from saved coordinates, restricted to each subset's observation period. | Spread (2.7), tensor (2.11), fractions (2.12); Sections 2.1 and 5.1. |
| [cpc.py](../code/cpc.py): `summarize`; [analysis.py](../code/analysis.py): `analyze` | Count inward/outward events, compute simulation fractions and survival, and retain bounds for unfinished trajectories. `summary.csv` also gives Wilson interval envelopes at the terminal observation time. | Probabilities (2.1)–(2.2), simulation estimates (2.4), unfinished-outcome bounds (2.67); Sections 2.7 and 5.1. |
| [cpc.py](../code/cpc.py), [cluster.py](../code/cluster.py) | Build the executable, run a trajectory or sequential sweep, submit Slurm arrays and request same-index continuation after a checkpoint. | Figure 17, Table 3, and Sections 5.1, 5.2, 5.4. |

The mathematical definitions of input controls and output quantities are also collected in [DETAILS.md](DETAILS.md) and [ANALYSIS.md](ANALYSIS.md).

## Reproducible examples and checks

| Files or command | Result | CPC_v04 reference |
|---|---|---|
| [../code/examples/cloud6.json](../code/examples/cloud6.json) and [inputs/cloud6.txt](../code/examples/cloud6.txt) | Eight short trajectories with `N=6`, `d=3`, `T=0.02`; per-trajectory output, `summary.csv`, `analysis/probabilities.csv`, and optional `analysis/geometry.csv`. | Settings (5.1), Table 3; Section 5.2. |
| [../code/examples/cloud50.json](../code/examples/cloud50.json) and [inputs/n50_d3_g0.txt](../code/examples/n50_d3_g0.txt) | One short trajectory with `N=50`, `d=3`, `T=0.02`. | Section 5.2. |
| [check_installation.py](../code/check_installation.py), [test_package.py](../code/test_package.py), [test_release.py](../code/test_release.py) | Compile the source; run 12 regression tests plus the short examples, analysis and sweep. Check exact continuation, integrity, parameter validation, statistics and Slurm command construction. | Table 3 and Section 5.4. The Slurm checks here use simulated scheduler responses. |
| [verify_reference.py](../code/verify_reference.py), or `python code/check_installation.py --reference` | Simulate 512 independent Brownian pairs at `T=0.05`; compare the sample mean and variance of their spread with exact formulas; save `REFERENCE_CHECK.json`. | Exact moments (5.5), reported check (5.6); Section 5.4. |
| [run_paper_examples.py](../code/run_paper_examples.py); [../code/examples/pair_k0.json](../code/examples/pair_k0.json), [pair_k4.json](../code/examples/pair_k4.json), [pair_k6.json](../code/examples/pair_k6.json), [pair.txt](../code/examples/pair.txt) | Three ensembles, each with `N=2`, `d=3`, `M=256`, for `kappa=0,4,6`. Each ensemble is stored in its own repository-root `results/paper/pair_k*` directory. | Settings (3.1), controls (5.2), example result (5.3); Figure 18, upper panels. |
| [../code/examples/geometry.json](../code/examples/geometry.json), [../code/examples/cloud6.txt](../code/examples/cloud6.txt) | One six-particle path with designated subset `I={1,2,3,4}`. Its coordinates and event records are stored in repository-root `results/paper/geometry`. | Settings (5.4); Figure 18, lower panels. |
| [make_figures.py](../code/make_figures.py), [figure_templates/pde_tail.txt](../code/figure_templates/pde_tail.txt) | Verify pair results, form simulated inward/outward fractions and Wilson intervals, and generate standalone `make_first_passage.m`. Its MATLAB calculations solve the backward PDE on two grids, then write `acceptance_first_passage.pdf/.png`, `reference_predictions.json`, and `pde_validation.json`. | Simulation estimates (2.4); probabilities `U_a,U_b` (2.55); PDE and data (2.56)–(2.57); reporting times (3.2), grid refinement (3.4); Figure 18, upper panels. |
| [make_figures.py](../code/make_figures.py), [figure_templates/geometry_template.txt](../code/figure_templates/geometry_template.txt) | Verify the geometry result and generate standalone `make_geometry.m`. Its MATLAB calculations show coordinates, principal axes and normalized spreads, and write `acceptance_geometry.pdf/.png` and `geometry_values.csv`. | Spread (2.7), shape tensor (2.11), fractions (2.12); Figure 18, lower panels. |
| [prepare_sample.py](../code/prepare_sample.py), [data/examples/](../data/examples/) | Verify the 7,732 supplied Fir result files in place; copying is optional. The sample contains 771 completed result records: 768 pair paths, one geometry path and two matched checkpoint-test copies. | Figure 18 and the live acceptance description in Section 5.4. |
| [matlab/make_first_passage.m](../code/matlab/make_first_passage.m), [matlab/make_geometry.m](../code/matlab/make_geometry.m) | Standalone scripts with the supplied Fir observations embedded. Run each directly in MATLAB to recreate the corresponding figure. | Figure 18. For newly computed observations, run `make_figures.py` on that result directory to generate the scripts. |

`run_paper_examples.py` calls the public sweep, summary and analysis commands, then `make_figures.py`. Its four examples contain **769 trajectories**. The two additional checkpoint-test copies in the supplied live sample are validation evidence. Figure preparation records the input-file hashes in `FIGURE_INPUTS.json` beside the generated scripts.

The generated MATLAB scripts contain their data, calculations and plotting instructions. `make_figures.py` reads the two `figure_templates` files and the four paper configurations and two geometries under `code/examples/`; it has no dependency on the historical validation folders.

## Execution evidence and computing cost

| Files | Measurement and scope | CPC_v04 reference |
|---|---|---|
| Generated `BUILD.json`, per-trajectory `ATTEMPTS.json`, `events.csv`, and `events.csv.meta.json` | Compiler/source/executable identity; attempt times and host; cumulative integration steps, force evaluations and elapsed trajectory time; processor time for the measured C call. These records are created for each new execution. | Elapsed time (3.11), processor time (5.7); Section 5.5. One physical trajectory's cost is counted once even when it has several subset outcomes. |
| [data/validation/fir/test-package/](../data/validation/fir/test-package/) and the sample's acceptance/allocation records | Exact driver and test code for the live Fir singleton array, including a forced checkpoint followed by same-index continuation. The test used an explicit `sbatch` wrapper invoking `cluster.worker`. | Section 5.4. Public `cpc.py slurm` submission and concurrent-array settings have the separate automated test scope stated in [VALIDATION.md](VALIDATION.md). |
| [data/validation/fir/telemetry/](../data/validation/fir/telemetry/) | Final Fir Slurm accounting, hardware records and derived timing tables. Batch-step peak memory includes the wrapper and child processes. | Section 5.5 and Table 4. New executions produce hardware- and filesystem-dependent timing measurements. |

The Fir sample and its execution records establish the reported example run. Reproducing the scientific statistics of Sections 3 and 4 requires those sections' full parameter and trajectory designs in addition to the solver source.

## Scope of this software package

This repository contains the Program Library solver, examples, verified sample and validation evidence. The larger experiments and figures in Sections 3 and 4 belong to the separately supplied paper materials. Their plotting scripts and summary tables are not included here. Figure 17 is a diagram in the paper; Figure 18 is reproduced by the two included MATLAB scripts.

See [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for execution routes, [ALGORITHM.md](ALGORITHM.md) for the mathematical walkthrough, and [SCRIPTS.md](SCRIPTS.md) for script responsibilities and generated files.
