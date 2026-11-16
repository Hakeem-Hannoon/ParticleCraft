# Model, parameters, and saved data

## Model

The implemented free-space model is

$$
dX_i=-\frac{\kappa}{N_0}\sum_{j\ne i}K_\varepsilon(X_i-X_j)\,dt+\sqrt{2}\,dB_i.
$$

Here N is the number of particles, d is the spatial dimension, and N0 is the parameter `denominator` (normally N). The Brownian motions of different particles and coordinates are independent. The default localized modification is

$$
K_\varepsilon(z)=\frac{z}{\max(|z|^2,\varepsilon^2)}.
$$

`interaction="softened"` instead uses z/(|z|²+epsilon²). Comparing these choices or decreasing epsilon assesses sensitivity to force modification; one fixed epsilon is not a proof of accuracy for the singular interaction.

The spread of the designated subset consisting of the first k labelled particles is

$$
R_I=\frac12\sum_{i=1}^{k}|X_i-\overline X_I|^2.
$$

The default `tag_boundaries="scaled"` uses a_I=a(k-1)/(N-1) and b_I=b(k-1)/(N-1). `single` uses a,b directly and requires exactly one monitored subset. The process is observed up to T. Each subset's first recorded inward or outward event is retained. Particle integration continues until all monitored subset outcomes are known or T is reached.

## Parameters in the JSON file

| Parameter | Meaning |
|---|---|
| `n`, `d` | Particle number N and spatial dimension d. |
| `kappa`, `denominator` | Attraction coefficient kappa and normalization N0. |
| `T` | Maximum physical observation time. |
| `a`, `b` | Inner and outer spread levels, with subset scaling as above. |
| `epsilon` | Force-modification radius in pair separation. |
| `hmax` | Basic maximum integration step before level refinement. |
| `level` | Refinement level ell; larger ell tightens the adaptive bounds. |
| `c_brown`, `c_drift`, `c_stiff` | Dimensionless Brownian, drift, and force-variation step controls. |
| `drift_multiplier` | Multiplies c_drift and c_stiff in tagged mode. The supplied settings give effective values 0.8 and 0.8. |
| `boundary_eta` | Controls additional step refinement near observation levels. |
| `boundary_factor` | Coefficient of the shifted boundary detector. |
| `crossing` | Detection rule; the examples use `shift`. |
| `method` | The simple interface uses adaptive stochastic Heun integration. |
| `tags` | Monitored subset sizes k. Each refers to the first k labels, not all combinations of k particles. |
| `geometry` | Text file of N rows and d coordinates per row, relative to the JSON file. |
| `seed` | Unsigned 64-bit random seed, written as a string to preserve all digits. |
| `trajectories` | Intended number of independent realizations; indices start at zero. |
| `coordinate_samples` | Number of quadratic-in-time observation targets. Initial, event, contraction-level, and terminal snapshots are also saved. |

Start with the example controls. Compare level ell with ell+1 and epsilon with epsilon/2, retaining seed and trajectory indices for matched comparisons. Assess probability, time, and geometry changes with their sampling uncertainty before relaxing numerical settings. The small installation example cannot establish tolerances.

## Coordinates and shape

Each line of `coordinates.jsonl` is a JSON object with `time`, `step`, `reason`, `k`, `target`, `n`, `d`, and `x`. The array x is flattened particle by particle. For example, in 3D the first six values are x1,y1,z1,x2,y2,z2.

`reason` is `initial`, `time`, `stage`, `event`, or `terminal`. For `time`, the actual time is the first accepted numerical state at or after the requested target. Multiple targets may share a state. For `stage`, k identifies the subset and target is its spread level. Event coordinates describe the numerical detector's accepted state. They are not interpolated exact boundary locations.

For a subset of k particles, calculate

$$
Q_I=\frac1k\sum_{i=1}^{k}(X_i-\overline X_I)(X_i-\overline X_I)^T.
$$

Its descending eigenvalues divided by trace(Q_I) describe shape. The relation to spread is R_I=k trace(Q_I)/2. A three-particle subset in 3D is necessarily planar. Use four or more particles for a full three-dimensional shape.

Coordinates can continue after one subset's own stopping event because other subset outcomes are still being followed. Restrict time/shape analyses to the appropriate observation period.

## Restarts and failures

The random state, particle coordinates, accepted-step state, and committed coordinate-file prefix are checkpointed together. The simple runner uses one process per trajectory; each trajectory has its own directory and operating-system lock.

Normal checkpoint exits are continued automatically. Other engine failures are retried at most twice with the same identity. Checkpoint corruption or incompatibility stops immediately. A successful process exit is accepted only if every designated event has an allowed terminal cause. Disk errors and invalid configurations are reported.

Checkpoints use the C engine's native binary format. Resume with the same executable on a compatible platform. Do not move Windows checkpoints to Linux or assume compatibility between different compiler builds. Parameters, geometry, event CSVs, and coordinate JSON files are portable. Cross-platform statistical consistency is a separate validation from exact same-build restart.

The package preserves completed outputs and checksums but does not maintain a second storage backup. Use storage appropriate to the study and copy valuable results.

## Computing cost

The `cost_primary=1` row in `events.csv` records the trajectory's cumulative integration steps, force evaluations, and computing wall time. Other subset rows are not additional trajectories. `ATTEMPTS.json` records elapsed time of individual executable attempts; do not add that to the cumulative trajectory time. Scheduler allocation and queue time must be obtained separately from Slurm.

## Scope of release candidate 0.2.0-rc1

The C numerical files are unchanged from the source for the additional CPC calculations (N=6,50,100,300). Windows GCC and Ubuntu GCC builds, local examples, restart/corruption tests, probability/geometry analysis and the free-Brownian moment check have passed. The Slurm submission and same-array-task requeue logic have automated tests with a simulated scheduler. This public interface has not been submitted to a live cluster. MSVC, Clang, macOS and cross-build binary checkpoints are not validated.

Author agreement on the distribution license and the final citation is still required before public release. No new license is inferred by this package.
