function config = lorenz96_dynamics_benchmark_config(profile)
%LORENZ96_DYNAMICS_BENCHMARK_CONFIG Reference dynamics-validation settings.

arguments
    profile (1,1) string {mustBeMember(profile, ["quick", "full"])}
end

config = lorenz96_benchmark_config(profile);
config.noise_fraction = 0.10;
config.row_count = 400;
config.recovery_noise_index = 3;
config.recovery_row_index = 4;
config.method_names = ["Weak SINDy", "SR3-L0", "L1", "ArcTan"];
config.method_display_names = ...
    benchmark_method_display_names(config.method_names);
config.dynamics_thresholds = [0.1, 0.3, 0.5];
config.pdf_edges = -20:0.25:20;
config.ode_relative_tolerance = 1e-8;
config.ode_absolute_tolerance = 1e-10;
config.state_magnitude_limit = 1e6;
config.validation_seed_master = 181000;

if profile == "quick"
    config.noise_fraction = 0.10;
    config.row_count = 40;
    config.time_grid = 0:0.02:2;
    config.weak_num_centers = 80;
    config.num_trials = 2;
    config.trial_seeds = config.master_seed + (1:config.num_trials);
    config.validation_num_initial_conditions = 3;
    config.validation_burn_in_time = 2;
    config.forecast_time_grid = 0:0.02:1;
    config.long_time_grid = 0:0.02:5;
    config.long_statistics_start_time = 1;
    config.strict_validation = false;
else
    config.validation_num_initial_conditions = 20;
    config.validation_burn_in_time = 20;
    config.forecast_time_grid = 0:0.01:5;
    config.long_time_grid = 0:0.01:200;
    config.long_statistics_start_time = 50;
    config.strict_validation = true;
end

config.validation_seeds = config.validation_seed_master + ...
    (1:config.num_trials);
end
