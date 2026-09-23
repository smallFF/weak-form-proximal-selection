function config = duffing_mechanics_benchmark_config(profile)
%DUFFING_MECHANICS_BENCHMARK_CONFIG Noisy nonlinear structural oscillator.

arguments
    profile (1,1) string {mustBeMember(profile,["quick","full"])}
end

config=struct();
config.profile=profile;
config.noise_fraction=0.05;
config.method_names=["Weak SINDy","SR3-L0","L1","ArcTan"];
config.method_display_names=benchmark_method_display_names(config.method_names);
config.stls_parameter_grid=logspace(-4,-0.3,12);
config.sr3_parameter_grid=logspace(-10,-1,10);
config.sr3_relaxation=100;
config.pg_parameter_grid=logspace(-4,-1,9);
config.max_iter=3000;
config.relative_tolerance=1e-6;
config.step_safety=0.99;
config.support_tolerance=1e-2;
config.polynomial_degree=3;
config.time_grid=(0:0.01:25)';
config.initial_state=[0;1.5];
config.damping=0.2;
config.linear_stiffness=-1;
config.cubic_stiffness=1;
config.weak_options=struct('tau',0.25,'num_centers',350, ...
    'phi_power',4,'overlap_frac',0.8);
config.master_seed=97000;
config.diagnostic_method="ArcTan";
config.potential_grid=linspace(-1.8,1.8,401);
config.basin_x_grid=linspace(-1.8,1.8,41);
config.basin_v_grid=linspace(-2.2,2.2,41);
config.basin_horizon=40;
config.basin_time_step=0.02;
config.basin_ode_options=odeset('RelTol',1e-8,'AbsTol',1e-10);
config.terminal_tolerance=0.10;
config.initial_condition_seed=98100;
config.nominal_initial_states=[0,0;0,1.5];
config.initial_condition_std=[0.03;0.03];
if profile=="quick"
    config.num_trials=2;
    config.ensemble_draws_per_nominal=20;
    config.strict_validation=false;
else
    config.num_trials=10;
    config.ensemble_draws_per_nominal=200;
    config.strict_validation=true;
end
config.trial_seeds=config.master_seed+(1:config.num_trials);
end
