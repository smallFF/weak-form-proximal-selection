# Nonconvex regularization for weak-form identification

MATLAB code and reference results for *Nonconvex Regularization for Weak-Form
Sparse Identification of Nonlinear Dynamics: Proximal Analysis and Model
Assessment*.

The package combines a common weak-form regression construction with sparse
term selection and assessment of the identified differential equations. It
contains explicit scalar proximal maps, fixed-step proximal-gradient analysis,
Lorenz--96 recovery and prediction studies, Burgers and Kuramoto--Sivashinsky
field reconstructions, and Duffing equilibrium and finite-time terminal-well
assessments.

Version **1.1.0** contains the algorithms, experiment configurations, reference
results and figure generators corresponding to the manuscript. The complete
package is available in this repository's `main` branch.

## Requirements

- MATLAB R2025b Update 5, the verified release;
- Image Processing Toolbox for PDE weak-form construction;
- Statistics and Machine Learning Toolbox for Student-t intervals;
- a POSIX shell for the optional structure check.

All example trajectories are synthetic and generated from the included
configurations and seeds. No external dataset download is required. Other
MATLAB releases have not been verified for this package.

## Start here

From the repository root:

```matlab
setup_paths();
experiment_catalog()
run("run_tests.m");
plan = run_experiment("all", Execute=false);
result = run_experiment("scalar-proximal-selection", WriteArtifacts=false);
```

The tests cover numerical behavior and bounded example workflows. Quick
profiles use reduced grids or replicate counts and do not reproduce the full
reported study. Full profiles retain the manuscript settings and can take
substantially longer:

```matlab
result = run_experiment("lorenz96-overcomplete", Profile="full", ...
    OutputRoot=fullfile(pwd, "local_runs", "overcomplete_full"));
```

The dispatcher refuses to overwrite existing artifacts. The Burgers and KS
single-realization examples and the sensitivity study have separate entry
points listed by `experiment_catalog` and in the reproduction guide.

Two figures can be exported directly from retained numerical records:

```matlab
reproduce_scalar_figure(fullfile(pwd, "local_runs", "scalar_figure"));
reproduce_ks_figure(fullfile(pwd, "local_runs", "ks_figure"));
```

Both require a new output directory. The scalar renderer preserves the actual
nonuniform grid coordinates and all four penalty panels. The KS renderer
reproduces the fitting-interval field comparison without re-identification or
integration. Other figure functions and their required inputs are listed in
[the paper-to-code map](docs/PAPER_CODE_MAP.md).

## Package contents

| Path | Purpose |
|---|---|
| `src/` | Weak-form construction and shared plotting utilities |
| `experiments/` | Solvers, fixed experiment configurations, analyses and figures |
| `reference_results/` | Reported numerical tables and retained arrays |
| `tests/` | Numerical regression tests and bounded example checks |
| `docs/PAPER_CODE_MAP.md` | Current main/supplement figure and table correspondence |
| `docs/REPRODUCIBILITY.md` | Commands, input provenance, output policy and cost distinctions |
| `CITATION.cff` | Software and associated-manuscript citation metadata |

Use `./tools/check_package.sh` for the structure and portability check.

## Interpreting the results

The complete scalar update compares zero with every feasible stationary
candidate. Its scalar global-minimization property and conditional convergence
of bounded exact vector iterations to a critical point are distinct results.
For the four finite-slope penalties, the supplied screened comparator agrees
with the complete map in the sufficient regime `0 < eta <= 1`. The main
Lorenz--96 recovery paths lie within this regime, so their recovery rankings
do not establish a benefit from scalar candidate completeness.

The expanded-library study and the compact-library dynamical comparison use
separate fitted models. Fewer spurious terms in the former do not resolve the
prediction contrast in the latter. PDE field comparisons reuse the fitting
interval, and Duffing terminal-well agreement concerns the sampled initial
states and finite evaluation time. These distinctions are retained in the
reference records and reproduction guide.

Method prefixes identify the data representation (`FD`: finite differences;
`WF`: weak form). `STLS`, `SR3` and `PG` denote sequential thresholded least
squares, sparse relaxed regularized regression and proximal gradient. The
suffix names the penalty.

## Citation and license

See [CITATION.cff](CITATION.cff). Software and documentation are distributed
under the [MIT License](LICENSE); the reference results are distributed under
[CC BY 4.0](LICENSE-DATA.md). No publication DOI is assigned by this package.
