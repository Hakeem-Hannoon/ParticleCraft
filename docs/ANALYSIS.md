# Definitions of the exported statistics

For a designated subset I, let tau_a and tau_b be the first recorded inward and
outward observation times. The incidence probabilities are

F_a(t) = P(tau_a <= t, tau_a < tau_b),
F_b(t) = P(tau_b <= t, tau_b < tau_a),
S(t) = 1 - F_a(t) - F_b(t).

The event file contains the numerical stopping time and event type for each
subset. `inner` and `shifted_inner` count as inward events; `outer` and
`shifted_outer` count as outward events. `horizon` means that neither observation
level was detected by T. Equal event-time values are included using <=.

For M intended trajectories, m_a(t) completed inward events and u unfinished
trajectories, the possible complete-ensemble simulation fraction lies in
[m_a(t)/M, (m_a(t)+u)/M]. The same calculation gives the outward fraction. For
survival, count completed paths with neither event by t and retain the same
uncertainty u/M. These three bounds are marginal: their separate upper endpoints
cannot generally occur together. When u=0, each pair of bounds is a single value
and the three fractions sum to one.

`probabilities.csv` evaluates these counts at equally spaced reporting times
between 0 and T. It uses recorded stopping times directly; coordinate snapshots
are not interpolated to construct these curves. It currently supplies missing-
outcome bounds, while `summary.csv` additionally supplies pointwise 95% Wilson
interval envelopes at T. With u unfinished trajectories, the interval extends
from the Wilson lower limit for m_a/M to the Wilson upper limit for (m_a+u)/M;
for a completed ensemble it is the usual Wilson interval. Missing-outcome
bounds and sampling intervals quantify
different uncertainties.

For k particles in I, the centroid is the average of their position vectors.
The shape tensor and spread are

Q_I = (1/k) sum_i (X_i - centroid)(X_i - centroid)^T,
R_I = (k/2) trace(Q_I).

`geometry.csv` gives Q in row-major order as a JSON list inside one CSV field.
Its descending eigenvalues and their fractions lambda_j/trace(Q_I) are also
JSON lists. Fractions are undefined at zero trace and are then stored as null.
A symmetric Jacobi eigensolver uses only Python's standard library. The tested
geometry examples are in d=2 and d=3; cost grows with dimension.

Each geometry row identifies the trajectory, subset, actual saved numerical
time, integration step, coordinate file and one-based line number. Duplicate
records of the same state are removed; observations after a subset's own event
time are excluded. A path continued to observe other subsets can have additional
coordinates in its raw file. The derived geometry table describes individual
saved paths. An ensemble average at a common time requires a stated sampling or
interpolation rule and is outside this command's scope.

Analysis verifies completion receipts and their artifact hashes. It accepts one
configuration per output folder. `PROVENANCE.json` records the analysis source
hash, configuration identity and every receipt used. Raw input files are retained.
