function config = lorenz96_benchmark_config(profile)
%LORENZ96_BENCHMARK_CONFIG Reproducible settings for the unified benchmark.

arguments
    profile (1,1) string {mustBeMember(profile, ["quick", "full"])}
end

config = struct();
config.profile = profile;
config.state_dimension = 6;
config.forcing = 8;
config.polynomial_degree = 2;
config.time_grid = 0:0.01:10;
config.initial_state = [1; 8; 8; 8; 8; 8];
config.initial_perturbation_std = 0.02;
config.weak_tau = 0.1;
config.weak_num_centers = 500;
config.weak_phi_power = 4;
config.weak_overlap_fraction = 0.8;
config.method_names = ["Standard SINDy", "Weak SINDy", "SR3-L0", ...
    "L1", "L1/2", "Log", "Rat", "ArcTan", "S-ArcTan"];
config.primary_figure_methods = ["Standard SINDy", "Weak SINDy", ...
    "SR3-L0", "L1", "Log", "ArcTan"];
config.penalty_summary_methods = ["L1", "L1/2", "Log", "Rat", ...
    "ArcTan", "S-ArcTan"];
config.method_display_names = ...
    benchmark_method_display_names(config.method_names);
config.stls_parameter_grid = logspace(-3, -0.3, 7);
config.pg_parameter_grid = logspace(-4, -1, 5);
config.sr3_parameter_grid = logspace(-10, -1, 10);
config.sr3_relaxation = 100;
config.bridge_max_iter = 1200;
config.bridge_relative_tolerance = 1e-7;
config.step_safety = 0.95;
config.support_tolerance = 1e-2;
config.master_seed = 81000;

if profile == "quick"
    config.max_iter = 1200;
    config.relative_tolerance = 1e-6;
    config.noise_levels = [0, 0.10];
    config.row_counts = [80, 240];
    config.num_trials = 2;
    config.strict_validation = false;
    config.condition_mask = true(numel(config.noise_levels), ...
        numel(config.row_counts));
else
    config.max_iter = 100000;
    config.relative_tolerance = 1e-6;
    config.noise_levels = [0, 0.05, 0.10, 0.20, 0.40];
    config.row_counts = [50, 100, 200, 400];
    config.num_trials = 10;
    config.strict_validation = true;
    config.condition_mask = false(numel(config.noise_levels), ...
        numel(config.row_counts));
    config.condition_mask(:, end) = true;
    [~, noise_ten_index] = min(abs(config.noise_levels - 0.10));
    config.condition_mask(noise_ten_index, :) = true;
end

config.trial_seeds = config.master_seed + (1:config.num_trials);
end
