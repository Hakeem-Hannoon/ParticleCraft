# Release validation - 1 November 2026

The numerical C files match `v30/cpc/r001/payload/src` byte for byte. Their
SHA-256 hashes are in SOURCE_IDENTITY.json. The files implement the additional
N=6,50,100,300 calculations; the older two-particle first-passage data have their
own provenance in the manuscript.

| Environment | Build and checks |
|---|---|
| Windows 11, Python 3.12, GCC 8.3 | C99 build; 12 regression tests; documented single-run, reuse, summary, geometry-analysis and sweep examples passed. |
| Ubuntu 24.04 under WSL2, Python 3.12, GCC 13.3 | Same build, 12 tests and example commands passed. |
| MATLAB R2025b | The unchanged optional viewer ran alone with the default MATLAB path and only its .m file present; eigenvalue fractions sum to one. |

The tests cover same-build checkpoint continuation with identical coordinate
output, completed-result verification, changed parameters, result corruption,
concurrent trajectory execution, incomplete-outcome bounds, sweep separation,
invalid inputs, shape eigenvalues, first-event counting and stopping-time filters.
Synthetic event-counting tests deliberately include inward, outward and
unfinished trajectories. Slurm tests exercise command quoting, preserved resource
options and requeue of the same array index. They do not contact a scheduler.

## Analytic Brownian check

`python verify_reference.py` runs 512 trajectories of a free Brownian pair in
three dimensions, with kappa=0, initial spread R0=1 and T=0.05. For this process,
R(T)/T has a noncentral chi-square distribution with d degrees of freedom and
noncentrality R0/T. Therefore

mean = R0 + d T,
v = variance = 4 R0 T + 2 d T^2,
fourth central moment = 3 v^2 + 48 d T^4 + 192 R0 T^3.

The test compares the sample mean with the exact mean using standard error
sqrt(v/M). For the unbiased sample variance, the standard error is
sqrt(2 v^2/(M-1) + (48 d T^4 + 192 R0 T^3)/M).
Both differences must be within five standard errors. The fixed test seed is
recorded in the report. Observation levels a=1e-8 and b=100 are far from R0; the
check fails if any path reaches either level before T.

| Quantity | Exact | Windows | Linux |
|---|---:|---:|---:|
| Mean spread | 1.15 | 1.13476122345 | 1.13476122345 |
| Unbiased sample variance | 0.215 | 0.20468951436 | 0.20468951436 |
| Mean difference / standard error | 0 | -0.744 | -0.744 |
| Variance difference / standard error | 0 | -0.681 | -0.681 |

This small test detects failures of the basic noise and spread calculations.
The paper contains the first-passage, time-step and force-modification comparisons
needed to assess interacting-particle observables. Identical numbers in this
example do not imply bitwise agreement for arbitrary cross-platform trajectories
or interchangeable binary checkpoints.

## Evidence and limitations

`validation/windows/` and `validation/linux/` contain command logs, machine-readable
check reports and analytic-check reports. `validation/MATLAB.log` records the
isolated optional viewer check. The installation checker writes new reports in
`validation/LOCAL_CHECK.*` when run on another machine.

Still pending: a live Slurm submission/requeue acceptance test. Requeue permission,
queue wait and filesystem behavior depend on the site. MSVC, Clang, macOS and
cross-build checkpoint migration have not been validated. The public interface
uses one CPU core per trajectory, with ensemble parallelism through Slurm arrays.
