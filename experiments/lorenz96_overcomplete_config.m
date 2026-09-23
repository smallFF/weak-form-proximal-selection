function config = lorenz96_overcomplete_config(profile)
%LORENZ96_OVERCOMPLETE_CONFIG Paired weak-form library-stress settings.

arguments
    profile (1,1) string {mustBeMember(profile, ["quick", "full"])}
end

base = lorenz96_benchmark_config(profile);
config = struct();
config.profile = profile;
config.state_dimension = base.state_dimension;
config.forcing = base.forcing;
config.time_grid = base.time_grid;
config.initial_state = base.initial_state;
config.initial_perturbation_std = base.initial_perturbation_std;
config.noise_fraction = 0.10;
config.weak_tau = base.weak_tau;
config.weak_num_centers = base.weak_num_centers;
config.weak_phi_power = base.weak_phi_power;
config.weak_overlap_fraction = base.weak_overlap_fraction;
config.method_names = ["Weak SINDy", "SR3-L0", "L1", "ArcTan"];
config.method_display_names = benchmark_method_display_names(config.method_names);
config.stls_parameter_grid = base.stls_parameter_grid;
config.pg_parameter_grid = base.pg_parameter_grid;
config.sr3_parameter_grid = base.sr3_parameter_grid;
config.sr3_relaxation = base.sr3_relaxation;
config.step_safety = base.step_safety;
config.support_tolerance = base.support_tolerance;
config.max_iter = base.max_iter;
config.relative_tolerance = base.relative_tolerance;
config.master_seed = 91000;

if profile == "quick"
    config.library_degrees = [2, 3];
    config.row_count = 80;
    config.num_trials = 2;
else
    config.library_degrees = [2, 4];
    config.row_count = 400;
    config.num_trials = 10;
end
config.trial_seeds = config.master_seed + (1:config.num_trials);
end
