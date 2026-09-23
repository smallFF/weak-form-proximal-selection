# Paper-to-code map

Associated manuscript: *Nonconvex Regularization for Weak-Form Sparse
Identification of Nonlinear Dynamics: Proximal Analysis and Model Assessment*.
The numbering below follows its main article and supplementary material.
Paths are relative to this repository. MATLAB functions in `experiments/`
are available after `setup_paths()`.

## Main article

| Component | Code / entry point | Reference input or result |
|---|---|---|
| Weak regression, Section 2 | `src/SparseIdentification_IntegralForm.m`, `src/compactPolynomialTestFunction.m`, `src/getLibrary.m` | Configurations in `experiments/*_config.m` |
| Table 1; scalar candidate construction | `nonconvex_penalty_value.m`, `prox_nonconvex_global.m` | Analytical definitions; no empirical table fitting |
| Algorithm 1; fixed-step iteration and refit | `PG_Nonconvex_Certified.m`, `solve_sparse_path.m` | Explicit `debias`, `zero_tolerance`, step and iteration options |
| Figure 1: scalar objective loss | `reproduce_scalar_figure(newDirectory)`; full recomputation: `run_experiment("scalar-proximal-selection", Profile="full", OutputRoot=newDirectory)` | `reference_results/scalar_proximal_selection/*.csv` |
| Figure 2: paired Lorenz--96 recovery | `lorenz96_benchmark_figure(d)`; full profile: `lorenz96-recovery` | `reference_results/lorenz96_recovery/replicate_metrics.mat` |
| Figure 3: expanded candidate library | `lorenz96_overcomplete_figure(d)`; full profile: `lorenz96-overcomplete` | `reference_results/lorenz96_overcomplete/benchmark_result.mat` |
| Figure 4: separate dynamical assessment | `lorenz96_dynamics_benchmark_figure(d.result)`; full profile: `lorenz96-dynamics` | `reference_results/lorenz96_dynamics/benchmark_result.mat` |
| Figure 5: Burgers field reconstruction | `run("experiments/burgers_example.m")` (generates data, identifies and integrates) | `reference_results/pde_examples/burgers_source_data.mat` |
| Figure 6: KS field reconstruction | `reproduce_ks_figure(newDirectory)`; full numerical calculation: `run("experiments/kuramoto_sivashinsky_example.m")` | `reference_results/pde_examples/kuramoto_sivashinsky_source_data.mat` |
| Figure 7: repeated PDE recovery | `pde_repeated_benchmark_figure(d)`; full profile: `pde-recovery` | `reference_results/pde_recovery/replicate_metrics.mat` |
| Figure 8: Duffing equilibrium and terminal wells | `duffing_mechanics_benchmark_figure(d)`; full profile: `duffing-mechanics` | `reference_results/duffing_mechanics/benchmark_result.mat` |

In the figure calls above, `d = load(referencePath)` loads the indicated MAT
file. The dynamical-assessment and solver-comparison files nest their data
under `result`; the other listed calls use the loaded structure directly. For example:

```matlab
setup_paths();
d = load(fullfile("reference_results", "lorenz96_recovery", ...
    "replicate_metrics.mat"));
f = lorenz96_benchmark_figure(d);
```

The functions return MATLAB figures. Pass `Overwrite=false` to `paperfig.export`
when exporting into a new output root. The `FIGxx_*` output names are stable
filenames; use this table to match them to the paper's figure numbers. The KS renderer labels the error as reintegration
over the fitting interval.

## Supplementary figures

| Figure | Code / construction | Source |
|---|---|---|
| S1: identification procedure | Schematic of `SparseIdentification_IntegralForm`, `prox_nonconvex_global`, `PG_Nonconvex_Certified` and `solve_sparse_path` | Conceptual diagram typeset with the manuscript; no numerical observations |
| S2: penalty functions | `penalty_proximal_map_figures` | Defined scalar penalties |
| S3: proximal maps | `penalty_proximal_map_figures` | Complete scalar maps at `eta=1`, 1601 inputs on `[-8,8]` |
| S4: fixed/adaptive-step comparison | `solver_bridge_figure(d.result)`; full profile: `solver-comparison` | `reference_results/solver_comparison/solver_bridge.mat` |
| S5: penalty-family recovery | `penalty_family_summary_figure(d)` | Main Lorenz--96 recovery MAT and `penalty_family_metrics.csv` |
| S6: terminal-well disagreement and distance to the sampled boundary | `refine_duffing_basin_result(d)` then `duffing_separatrix_margin_analysis` and `duffing_separatrix_margin_figure` | Duffing MAT; `reference_results/duffing_separatrix/*.csv` |

The S4 MAT file is the retained manuscript-matched comparison: both solvers
use a 1200-iteration budget and relative-change tolerance of `1e-7`. The fixed
step reaches the budget without meeting the tolerance; adaptive BB stops at
292 iterations. Loading this cache and calling `solver_bridge_figure(d.result)`
only redraws the recorded comparison. The `solver-comparison` full profile
reruns the numerical calculation.

The S6 representative grid is 161 by 201. Reconstructing it requires numerical
integration; the full grid is not cached as a MAT file in the package. The
paired initial-state outcomes and the source/summary tables remain available.
The scalar-penalty figures can be written with:

```matlab
penalty_proximal_map_figures(WriteArtifacts=true, OutputRoot=newDirectory);
```

## Supplementary tables and scoring definitions

| Table / section | Code or records |
|---|---|
| S1: scalar penalties | `nonconvex_penalty_value.m`, `prox_nonconvex_global.m` |
| S2: paired experimental design | `lorenz96_benchmark_config.m` and solver options |
| S3: path termination | `lorenz96_recovery/path_point_summary.csv` |
| S4: parameter endpoints | `lorenz96_sensitivity/parameter_endpoint_summary.csv` |
| S5: 13-point parameter grid | `lorenz96_sensitivity/parameter_grid_summary.csv` |
| S6: support thresholds | `lorenz96_sensitivity/support_tolerance_contrasts.csv` |
| S7: runtime summary | `lorenz96_sensitivity/runtime_summary.csv` |
| S8: selected runtime and iterations | Main recovery MAT: `raw.solver_time`, `raw.selected_iterations` |
| S9: paired SR3 comparison | `lorenz96_recovery/paired_sr3_contrasts.csv` |
| S10: secondary dynamical quantities | `lorenz96_dynamics/aggregate_metrics.csv` and its MAT |
| S11: paired optimizer comparison | `lorenz96_recovery/paired_optimizer_contrasts.csv` |
| Section S6: scoring empty candidate supports | `solve_sparse_path.m` implements the restricted refit and BIC definition; the mathematical argument and fixed-data checks are reported in the supplementary manuscript |

The table paths in this section start under `reference_results/`. Sensitivity
summaries are generated by `run_lorenz96_sensitivity_studies.m`. Runtime values
are retained measurements on the original machine, not portable equality
checks. Mathematical proofs are in the supplementary manuscript; the software
checks numerical implementations and does not constitute a formal proof.
