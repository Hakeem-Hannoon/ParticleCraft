# Maintenance and releases

ParticleCraft accompanies **ParticleCraft: An Adaptive Algorithm for Brownian Particle Systems with Singular Attraction**. The solver version is **0.2.0-rc1**; equation, section and figure references use the **CPC_v04** manuscript.

## Package contents

`code/` contains the solver, orchestration, figure scripts and tests. `code/examples/` contains runnable configurations and starting coordinates. `data/` contains supplied observations and historical execution evidence, including the inputs used for those recorded runs. `docs/` contains user and mathematical references. Preserve relative paths within these directories.

The numerical C source hashes are recorded in [SOURCE_IDENTITY.json](SOURCE_IDENTITY.json). The single distribution inventory is [FILE_MANIFEST.json](FILE_MANIFEST.json); it excludes itself to avoid a circular checksum. Scientific observations are unchanged from the original Program Library. Execution metadata has been sanitized; see [validation and provenance](VALIDATION.md).

## Validation

From the repository root:

```bash
python3 code/verify_release.py
python3 code/check_installation.py --reference
python3 -m unittest discover -s code -p 'test_*.py' -v
python3 code/prepare_sample.py --verify-only
python3 code/make_figures.py data/examples --output results/figures
```

GitHub Actions is configured to run these checks on Linux and retain installation reports. MATLAB rendering and live Slurm execution are separate checks. See [VALIDATION.md](VALIDATION.md) for the scope of recorded results.

## Retaining results

Keep supplied observations, per-path inputs, build identities, completion receipts, checkpoints and historical validation together. Repeated metadata makes each trajectory independently verifiable; removing it breaks sample checksums or completion verification. The historical Fir software snapshot documents the recorded run; use `code/` for new runs.

Generated simulations, figures and local validation reports belong under the ignored root `results/` directory; the executable belongs under ignored `code/build/`. Caches and generated figure scripts can be regenerated. Unique simulations and their restart state should be retained or archived with inputs and provenance. Review new execution logs for local paths and account identifiers before selecting them for distribution.

## Preparing a release

Update manifest entries only for reviewed file changes. Run validation, commit the complete reviewed tree, and tag the revision accompanying the paper. A release archive must contain exactly the manifest-listed files plus `docs/FILE_MANIFEST.json`, preserving paths under a single package directory. Exclude `.git/`, caches, local build products and `results/`. Verify the extracted archive with `python3 code/verify_release.py`.

Keep the manuscript's program name, authors, commands and paths consistent with this package. The [reproduction guide](REPRODUCIBILITY.md#working-directory-and-manuscript-commands) maps the draft's older paths to the current layout. Add a paper DOI or release identifier to the citation when assigned.
