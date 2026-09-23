function config = pde_repeated_benchmark_config(profile)
%PDE_REPEATED_BENCHMARK_CONFIG Independent-noise PDE recovery design.

arguments
    profile (1,1) string {mustBeMember(profile,["quick","full"])}
end

config = struct();
config.profile = profile;
config.system_names = ["Burgers", "Kuramoto--Sivashinsky"];
config.noise_fraction = 0.10;
config.method_names = ["Weak SINDy", "SR3-L0", "L1", "ArcTan"];
config.method_display_names = ...
    benchmark_method_display_names(config.method_names);
config.stls_parameter_grid = logspace(-4, -0.3, 12);
config.sr3_parameter_grid = logspace(-10, -1, 10);
config.sr3_relaxation = 100;
config.pg_parameter_grid = logspace(-4, -1, 9);
config.max_iter = 3000;
config.relative_tolerance = 1e-6;
config.step_safety = 0.99;
config.support_tolerance = 1e-2;
config.master_seed = 93000;

if profile == "quick"
    config.num_trials = 2;
    config.regression_rows = 1500;
    config.strict_validation = false;
else
    config.num_trials = 10;
    config.regression_rows = 6000;
    config.strict_validation = true;
end
config.trial_seeds = config.master_seed + (1:config.num_trials);
end
