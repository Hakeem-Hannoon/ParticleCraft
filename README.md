# ParticleCraft: An Adaptive Algorithm for Brownian Particle Systems with Singular Attraction

Code, reproducible examples, and verified sample results accompanying the paper. The program simulates Brownian particles with mutual attraction and records contraction, expansion, and the shapes of designated particle groups. C runs the simulation, Python manages and analyzes it, and MATLAB draws the example figures.

## Package layout

```text
code/       C solver, Python commands and tests, MATLAB figure scripts
data/       Supplied observations and historical validation evidence
docs/       Mathematical reference, run guide and reproduction instructions
results/    Generated locally; excluded from the distribution
```

`data/` contains supplied files; `results/` contains newly generated files. Runnable configurations and starting coordinates live in `code/examples/`.

The paper release is [v0.2.0-rc1](https://github.com/Hakeem-Hannoon/ParticleCraft/releases/tag/v0.2.0-rc1). New ensembles default to Threefry4x64-20. The four Section 5 configurations select the stream used for the paper to reproduce the archived sample.

Start with `code/cpc.py` for simulations, `code/prepare_sample.py` to verify supplied results, and `code/make_figures.py` to prepare plots. Example inputs are in [`code/examples/`](code/examples/); saved trajectories are in `data/examples/`. The [script reference](docs/SCRIPTS.md) describes the remaining files.

## Quick start

Use Python 3.10 or newer and GCC with C99 support. Python needs no extra packages. MATLAB is only required for plots; the supplied scripts were tested with R2025b. On Windows use `python` instead of `python3`.

From the repository root:

```bash
python3 code/verify_release.py
python3 code/check_installation.py --reference
python3 code/cpc.py run code/examples/cloud6.json results/cloud6
python3 code/cpc.py summarize results/cloud6
python3 code/cpc.py analyze results/cloud6 --geometry
```

The checker builds the solver and ends with `ALL LOCAL CHECKS PASSED`. The example runs eight six-particle paths. Use a new output folder whenever you change inputs or rebuild. See the [run guide](docs/RUN_GUIDE.md) for compiler options, single trajectories, continuation, and Slurm submission.

## Example figures

Choose one route from the repository root:

```bash
# Reuse the supplied observations:
python3 code/prepare_sample.py --verify-only
python3 code/make_figures.py data/examples --output results/figures

# Or recompute all 769 scientific example paths:
python3 code/run_paper_examples.py
```

From the repository root, open `results/figures/` in MATLAB for supplied observations, or `results/paper_figures/` for fresh simulations. Run `make_first_passage` and `make_geometry` to recreate the first-passage probability and subset geometry panels of Figure 17 (“Reproducible examples”). The two scripts in `code/matlab/` can also run directly with their embedded observations.

These commands reproduce the small Section 5 examples. The larger Sections 3–4 experiments require separate paper materials. See [reproducibility instructions](docs/REPRODUCIBILITY.md) for expected results, [validation and resource information](docs/VALIDATION.md) for time and storage, and the [paper-to-code map](docs/PAPER_MAP.md) for equation and figure references.

## Reference documentation

[Mathematics](docs/ALGORITHM.md) · [Settings and files](docs/DETAILS.md) · [Statistics](docs/ANALYSIS.md) · [Scripts and outputs](docs/SCRIPTS.md) · [Validation](docs/VALIDATION.md) · [Maintenance and releases](docs/REPOSITORY.md)

## Citation

If you use this software or the accompanying paper, please cite:

```bibtex
@misc{hannoon2026particlecraftadaptivealgorithmbrownian,
      title={ParticleCraft: An Adaptive Algorithm for Brownian Particle Systems with Singular Attraction}, 
      author={Hakeem Hannoon and Damir Kinzebulatov and Alexey Shevyakov},
      year={2026},
      eprint={2612.08512},
      archivePrefix={arXiv},
      primaryClass={physics.comp-ph},
      url={https://arxiv.org/abs/2612.08512}, 
}
```

Paper: [arXiv:2612.08512](https://arxiv.org/abs/2612.08512).
