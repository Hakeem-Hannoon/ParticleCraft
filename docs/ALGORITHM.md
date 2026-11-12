# Numerical algorithm

This walkthrough explains the implemented model, adaptive integration, first-event detection, and statistical interpretation. See [parameter definitions](DETAILS.md) for input controls, [statistics](ANALYSIS.md) for exported quantities, and [the paper map](PAPER_MAP.md) for equation references.

## 1. Define the particle model and observations

Each particle has independent Brownian motion and an attractive drift:

$$
dX_i = b_i(X)\,dt + \sqrt{2}\,dB_i,\qquad
b_i(X)=-\frac{\kappa}{N_0}\sum_{j\ne i}K_\varepsilon(X_i-X_j).
$$

The usual normalization is $N_0=N$. The default capped kernel is $K_\varepsilon(z)=z/\max(|z|^2,\varepsilon^2)$; the optional softened comparison uses $z/(|z|^2+\varepsilon^2)$. Thus close particle pairs have a modified force at finite resolution. Sensitivity to this modification is assessed by varying $\varepsilon$.

A monitored subset consists of the **first $k$ particle labels**, not every possible combination. Its spread and shape are

$$
R_I=\frac12\sum_{i\in I}|X_i-\bar X_I|^2,\qquad
Q_I=\frac1k\sum_{i\in I}(X_i-\bar X_I)(X_i-\bar X_I)^T,
\qquad R_I=\frac{k}{2}\mathrm{tr}(Q_I).
$$

Here $\mathrm{tr}(Q_I)$ is the trace: the sum of the diagonal entries of $Q_I$.

For the default scaled boundaries, $a_I=a(k-1)/(N-1)$ and $b_I=b(k-1)/(N-1)$. Each subset is observed until an inward event, an outward event, or the horizon $T$. These are finite-level first-passage observations, not detection of an exact mathematical collision at zero spread.

## 2. Choose a step and preserve the Brownian path

At the accepted state, calculate the force, particle-separation information, and unresolved subsets' spreads. The next step must satisfy bounds for Brownian displacement, drift, force variation and proximity to observation levels, together with the maximum-step and refinement settings.

If a stored Brownian interval is too long, split it dyadically using a Brownian bridge. For a parent increment of duration $h$ and an independent standard normal vector $Z$:

$$
\Delta W_L=\tfrac12\Delta W+\sqrt{h/4}\,Z,\qquad
\Delta W_R=\Delta W-\Delta W_L.
$$

The children sum to the parent. The unused right increment is retained for later steps, so refinement preserves the sampled path rather than drawing a replacement increment.

## 3. Advance with stochastic Heun and detect first exits

With the same noise increment in the predictor and corrector:

$$
Y=X+h\,b(X)+\sqrt2\,\Delta W,\qquad
X_{\mathrm{new}}=X+\tfrac h2\bigl(b(X)+b(Y)\bigr)+\sqrt2\,\Delta W.
$$

The default shifted detector adjusts the inward/outward levels in square-root-spread coordinates according to the step size. It checks unresolved subsets before and after advancing, reducing the bias from crossings that occur between numerical observations. Initial events use the actual boundaries. `boundary_eta` controls step refinement near boundaries, while `boundary_factor` controls the detector shift; they serve different purposes.

```mermaid
flowchart TD
    A[Initialize trajectory or resume checkpoint] --> B{Unresolved subsets and time remaining?}
    B -- Yes --> C[Choose step from force and boundary bounds]
    C --> D[Split Brownian increment to fit the step]
    D --> E[Check boundaries; take Heun step if needed; check again]
    E --> F[Save observations and periodic checkpoints]
    F --> B
    B -- No --> G[Finalize, verify and aggregate outcomes]
```

Initialization records any events already at the actual boundaries. Each accepted step consumes its Brownian increment, retaining unused subdivisions. A detected subset retains its first outcome while integration continues for the others. Unresolved subsets at $T$ receive `horizon`. Operational interruption checkpoints the realization for continuation; numerical failure is not counted as a completed scientific outcome.

## 4. Save reproducible paths and aggregate outcomes

Each trajectory has an identity tied to its configuration, geometry, seed/index and build. Checkpoints retain coordinates, integration state, random state and pending Brownian increments together. Exact continuation requires the same executable and a compatible platform; binary checkpoints are not generally portable between builds.

After verifying completion receipts and hashes, count inward events, outward events and survival. With $M$ intended paths, $m_a(t)$ completed inward events by time $t$, and $u$ unfinished paths, the complete-ensemble inward fraction is bounded by

$$
\frac{m_a(t)}{M}\le\widehat F_a(t)\le\frac{m_a(t)+u}{M}.
$$

Analogous bounds apply to outward events and survival. Missing-outcome bounds differ from sampling uncertainty: `summary.csv` additionally reports Wilson interval envelopes at the terminal time. Shape analysis uses eigenvalues of $Q_I$ normalized by its trace, and excludes coordinates after each subset's own stopping event.

## 5. Check numerical accuracy

The verification strategy combines exact free-Brownian spread moments, two-particle backward-equation comparisons, time-step refinement and force-radius variation. For matched comparisons retain seed and trajectory index. A small successful installation check establishes that those checks passed; it does not establish numerical tolerances for every parameter regime. See [validation scope](VALIDATION.md) and the manuscript's Section 2 for the full derivation and controls.
