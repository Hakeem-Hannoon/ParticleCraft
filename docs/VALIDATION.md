# Validation and provenance

The numerical C source is unchanged from the original 0.2.0-rc1 Program Library. Python orchestration and example paths have been revised for this distribution. Source hashes are retained in [SOURCE_IDENTITY.json](SOURCE_IDENTITY.json).

## Historical platform checks

- Windows 11, GCC 8.3, Python 3.12: compilation, 12 regression tests, short examples, reuse, analysis, sweeps and the 512-path Brownian reference check passed.
- Ubuntu 24.04 under WSL2, GCC 13.3, Python 3.12: the same checks passed.
- MATLAB R2025b: the first-passage and geometry scripts ran independently in empty folders; their figures were inspected.

The 12 regression tests exercise same-build continuation, corruption and parameter-change detection, exclusion of simultaneous execution of one path, sweep isolation, probability counts and incomplete-outcome bounds, first-event filtering, shape eigenvalues, and Slurm command/requeue decisions. Scheduler tests use simulated responses.

On 2 November 2026 the original assembled package passed `check_installation.py --reference` on Windows 11 with Python 3.12.14 and GCC 8.3. A fresh `run_paper_examples.py` completed 769 trajectories, summaries, analysis and both MATLAB scripts. MATLAB R2025b produced the PDF/PNG figures. These records are in [`outputs/validation/package/historical/`](../outputs/validation/package/historical/); they describe that earlier package, not a fresh execution of this revised tree.

## Live Fir evidence

The supplied sample comes from Slurm job 1859237 on Fir. The test compiled the source, passed 12 regression tests, completed 769 scientific paths, and compared uninterrupted and restarted copies of a short trajectory. The restarted copy checkpointed after seven steps and continued through requeue on a second node. Coordinates and event outcomes matched exactly, excluding execution times. The sample contains 771 completion records, including these two restart-test copies.

The test used one CPU, 1 GiB requested memory and a ten-minute limit per allocation. Slurm recorded 194 and 84 seconds, with batch-step peak resident memory of 91.50 and 88.00 MiB. The final allocation completed with exit code zero. Hardware and per-path timings supporting Section 5.5 and Table 4 are in [`outputs/validation/fir/telemetry/`](../outputs/validation/fir/telemetry/).

The live test used an explicit single-index wrapper around `cluster.worker`. The public `cpc.py slurm` command has automated submission tests; concurrent arrays through that command remain a separate live acceptance check. Requeue depends on site permissions. MSVC, Clang, macOS native execution and checkpoint migration between compiler builds have not been validated.

## Revised package checks

The preparation and figure integrity suite passed all 14 tests. Sample verification checked 7,732 manifest entries; figure preparation verified all 769 scientific paths and generated both MATLAB scripts. These checks exercise the supplied-data route without compiling the solver.

Native validation on the local macOS ARM64 system stopped before regression tests: the default compiler required unavailable Apple developer tools, and Homebrew GCC 15 stopped at missing SDK header `_bounds.h`. Fresh native regression/reference checks and fresh simulations of this revised package remain unverified. MATLAB rendering was not repeated. Local diagnostics are excluded from the distribution; new installation checks write reports to `results/validation/`, or the directory specified with `--report-dir`.

## Provenance and sanitization

The supplied data is a sanitized derivative of the original Program Library archives. Personal account paths and host identifiers in execution metadata were replaced, and associated receipts and checksums were updated. Distribution checksums establish integrity of these files, not byte identity with the original archives.

Comparison with the original sample archive confirmed:

- All four numerical C source files are identical.
- All 771 copies each of `events.csv`, `coordinates.jsonl`, `CONFIG.json`, `geometry.txt`, and `IDENTITY.json`, plus three `summary.csv` files, are identical.
- All 7,733 sample archive members are present. Of these, 2,320 differ: 771 each of `ATTEMPTS.json`, `BUILD.json`, and `COMPLETE.json`, plus seven top-level metadata/log/manifest files.
- The three historical acceptance drivers are identical. Five files in the extracted historical software snapshot differ: its manifest, source-identity metadata, and three Windows validation records. No snapshot files are missing.

The historical snapshot under `outputs/validation/fir/test-package/` supports interpretation of the recorded run. Statements within its historical documentation about byte preservation describe the earlier packaging; this section records the sanitization status of the current distribution. The current executable instructions are in [README.md](../README.md) and [RUN_GUIDE.md](RUN_GUIDE.md).

## Storage and computing resources

The supplied sample contains 7,088,277 bytes across 7,733 files including its manifest, before the three additional installation inputs. Generated MATLAB scripts and their input-hash record add approximately 104 KB; MATLAB figures require additional space. An optional working copy adds approximately 7.1 MB. Thousands of small files can occupy more disk space than their summed contents.

Verification in place requires no persistent sample copy. Fresh-simulation runtime and storage have not been measured for this revised package on the local machine. Coordinate sampling, trajectory count, observation time, filesystem and hardware affect resource use. Historical allocation timings include driver work and do not predict local simulation time; use the per-trajectory telemetry when studying simulation cost.
