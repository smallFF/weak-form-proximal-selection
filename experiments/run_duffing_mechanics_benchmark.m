function result = run_duffing_mechanics_benchmark(config, options)
%RUN_DUFFING_MECHANICS_BENCHMARK Recover a noisy cubic-stiffness oscillator.
%
% The system is a free-decay Duffing oscillator used as a nonlinear
% structural-dynamics case. Each replicate is an independent two-channel
% sensor-noise realization; methods are paired on the same weak system.

arguments
    config (1,1) struct
    options.WriteArtifacts (1,1) logical = true
    options.OutputRoot (1,1) string = ""
    options.Overwrite (1,1) logical = false
end

root=fileparts(fileparts(mfilename('fullpath')));
addpath(root); addpath(fullfile(root, 'src'));
addpath(fileparts(mfilename('fullpath')));
validate_config(config);

rhs=@(~,state)[state(2); (-config.damping*state(2) ...
    -config.linear_stiffness*state(1)-config.cubic_stiffness*state(1)^3)];
ode_options=odeset('RelTol',1e-10,'AbsTol',1e-10);
[time,clean]=ode45(rhs,config.time_grid,config.initial_state,ode_options);
[~,charset]=getLibrary(zeros(1,2),config.polynomial_degree);
xi_true=zeros(numel(charset),2);
xi_true(strcmp(charset,'x2'),1)=1;
xi_true(strcmp(charset,'x1'),2)=-config.linear_stiffness;
xi_true(strcmp(charset,'x2'),2)=-config.damping;
xi_true(strcmp(charset,'x1x1x1'),2)=-config.cubic_stiffness;

n_methods=numel(config.method_names); n_trials=config.num_trials;
raw=struct('precision',nan(n_methods,n_trials), ...
    'recall',nan(n_methods,n_trials),'f1',nan(n_methods,n_trials), ...
    'exact_support',nan(n_methods,n_trials), ...
    'coefficient_error',nan(n_methods,n_trials), ...
    'solver_time',nan(n_methods,n_trials), ...
    'selected_parameter',nan(n_methods,n_trials,2), ...
    'converged',false(n_methods,n_trials,2), ...
    'xi',nan(numel(charset),2,n_methods,n_trials));
representative=struct();

state_scale=std(clean,0,1);
for trial=1:n_trials
    stream=RandStream('mt19937ar','Seed',config.trial_seeds(trial));
    noisy=clean+config.noise_fraction*state_scale.* ...
        randn(stream,size(clean));
    weak=SparseIdentification_IntegralForm(time,noisy);
    weak.getLibrary_WeakFormConv(config.polynomial_degree, ...
        config.weak_options);
    A=weak.A; B=weak.b;

    for method_index=1:n_methods
        [method,grid]=method_spec(config.method_names(method_index),config);
        xi=zeros(size(xi_true)); method_clock=tic;
        for state_index=1:2
            path=solve_sparse_path(A,B(:,state_index),method,grid, ...
                max_iter=config.max_iter,rel_tol=config.relative_tolerance, ...
                step_safety=config.step_safety, ...
                debias=true,zero_tolerance=config.support_tolerance);
            xi(:,state_index)=path.xi;
            raw.selected_parameter(method_index,trial,state_index)= ...
                path.selected_parameter;
            raw.converged(method_index,trial,state_index)= ...
                path.converged(path.selected_index);
        end
        raw.solver_time(method_index,trial)=toc(method_clock);
        raw.xi(:,:,method_index,trial)=xi;
        metrics=evaluate_sparse_model(xi,xi_true,config.support_tolerance);
        for field=["precision","recall","f1","coefficient_error"]
            raw.(field)(method_index,trial)=metrics.(field);
        end
        raw.exact_support(method_index,trial)=double(metrics.exact_support);

        if trial==1 && config.method_names(method_index)=="ArcTan"
            representative=struct('time',time,'clean',clean,'noisy',noisy, ...
                'xi',xi,'charset',{charset});
        end
    end
    fprintf('[Duffing] replicate %d/%d (seed %d)\n', ...
        trial,n_trials,config.trial_seeds(trial));
end

rhs_identified=@(~,state)(getLibrary(state.', ...
    config.polynomial_degree)*representative.xi).';
try
    [time_id,state_id]=ode45(rhs_identified,time,config.initial_state, ...
        ode_options);
    complete=numel(time_id)==numel(time) && all(isfinite(state_id),'all');
catch
    time_id=time; state_id=nan(size(clean)); complete=false;
end
if numel(time_id)~=numel(time)
    state_id=interp1(time_id,state_id,time,'linear',NaN);
end
representative.identified=state_id;
representative.trajectory_complete=complete;
representative.trajectory_error=norm(state_id-clean,'fro')/norm(clean,'fro');

double_well=evaluate_double_well_replicates(config,raw,charset);

summary=struct();
for field=["precision","recall","f1","coefficient_error","solver_time"]
    summary.(field)=summarize_replicates(raw.(field),2);
end
summary.exact_support=summarize_binary_replicates(raw.exact_support,2);
result=struct('config',config,'time',time,'clean',clean, ...
    'charset',{charset},'xi_true',xi_true,'raw',raw,'summary',summary, ...
    'representative',representative,'double_well',double_well, ...
    'artifacts',struct());
if options.WriteArtifacts
    result.artifacts=write_artifacts(result,options.OutputRoot,options.Overwrite);
end
end

function validate_config(config)
required={'profile','noise_fraction','method_names','num_trials', ...
    'trial_seeds','time_grid','weak_options','diagnostic_method', ...
    'potential_grid','basin_x_grid','basin_v_grid','basin_horizon', ...
    'basin_time_step','terminal_tolerance','initial_condition_seed', ...
    'nominal_initial_states','initial_condition_std', ...
    'ensemble_draws_per_nominal'};
missing=required(~isfield(config,required));
if ~isempty(missing)
    error('run_duffing_mechanics_benchmark:MissingConfig', ...
        'Missing fields: %s.',strjoin(missing,', '));
end
if config.num_trials<2 || ...
        numel(unique(config.trial_seeds))~=config.num_trials
    error('run_duffing_mechanics_benchmark:InvalidReplicates', ...
        'At least two unique sensor-noise seeds are required.');
end
end

function double_well=evaluate_double_well_replicates(config,raw,charset)
method_index=find(config.method_names==config.diagnostic_method,1);
if isempty(method_index)
    error('run_duffing_mechanics_benchmark:MissingDiagnosticMethod', ...
        'diagnostic_method must appear in method_names.');
end

[x0,v0]=ndgrid(config.basin_x_grid,config.basin_v_grid);
basin_states=[x0(:).';v0(:).'];
stream=RandStream('mt19937ar','Seed',config.initial_condition_seed);
n_nominal=size(config.nominal_initial_states,2);
n_per=config.ensemble_draws_per_nominal;
ensemble_states=zeros(2,n_nominal*n_per);
nominal_index=zeros(1,n_nominal*n_per);
for index=1:n_nominal
    columns=(index-1)*n_per+(1:n_per);
    ensemble_states(:,columns)=config.nominal_initial_states(:,index)+ ...
        config.initial_condition_std.*randn(stream,2,n_per);
    nominal_index(columns)=index;
end

n_trials=config.num_trials;
n_draws=size(ensemble_states,2);
double_well=struct();
double_well.method=config.diagnostic_method;
double_well.ensemble_initial_states=ensemble_states;
double_well.ensemble_nominal_index=nominal_index;
double_well.basin_initial_states=basin_states;
double_well.basin_agreement=nan(1,n_trials);
double_well.right_fraction_exact=nan(1,n_trials);
double_well.right_fraction_identified=nan(1,n_trials);
double_well.well_location_error=nan(1,n_trials);
double_well.barrier_error=nan(1,n_trials);
double_well.classified_fraction_exact=nan(1,n_trials);
double_well.classified_fraction_identified=nan(1,n_trials);
double_well.topology_valid=false(1,n_trials);
double_well.failure_message=strings(1,n_trials);
double_well.exact_terminal_well=zeros(n_trials,n_draws);
double_well.identified_terminal_well=zeros(n_trials,n_draws);

for trial=1:n_trials
    xi_trial=raw.xi(:,:,method_index,trial);
    try
        diagnostic=duffing_double_well_metrics( ...
            config,xi_trial,charset,ensemble_states);
        double_well.basin_agreement(trial)=diagnostic.basin_agreement;
        double_well.right_fraction_exact(trial)= ...
            diagnostic.right_fraction_exact;
        double_well.right_fraction_identified(trial)= ...
            diagnostic.right_fraction_identified;
        double_well.well_location_error(trial)= ...
            norm(diagnostic.stable_equilibria-[-1,1])/sqrt(2);
        double_well.barrier_error(trial)= ...
            abs(diagnostic.barrier_height-0.25);
        double_well.classified_fraction_exact(trial)= ...
            diagnostic.classified_fraction_exact;
        double_well.classified_fraction_identified(trial)= ...
            diagnostic.classified_fraction_identified;
        double_well.exact_terminal_well(trial,:)= ...
            diagnostic.exact_terminal_well;
        double_well.identified_terminal_well(trial,:)= ...
            diagnostic.identified_terminal_well;
        double_well.topology_valid(trial)=true;
    catch error_info
        double_well.failure_message(trial)=string(error_info.message);
    end
end

try
    double_well.representative=duffing_double_well_metrics( ...
        config,raw.xi(:,:,method_index,1),charset,basin_states);
catch error_info
    double_well.representative=struct('topology_valid',false, ...
        'failure_message',string(error_info.message));
end
double_well.summary=struct( ...
    'basin_agreement',summarize_replicates( ...
        double_well.basin_agreement,2), ...
    'right_fraction_exact',summarize_replicates( ...
        double_well.right_fraction_exact,2), ...
    'right_fraction_identified',summarize_replicates( ...
        double_well.right_fraction_identified,2), ...
    'well_location_error',summarize_replicates( ...
        double_well.well_location_error,2), ...
    'barrier_error',summarize_replicates( ...
        double_well.barrier_error,2));
end

function [method,grid]=method_spec(name,config)
switch name
    case "Weak SINDy"
        method=struct('name',char(name),'solver','STLS','penalty','');
        grid=config.stls_parameter_grid;
    case "SR3-L0"
        method=struct('name',char(name),'solver','SR3','penalty','L0', ...
            'relaxation',config.sr3_relaxation);
        grid=config.sr3_parameter_grid;
    case "L1"
        method=struct('name',char(name),'solver','PG','penalty','L1');
        grid=config.pg_parameter_grid;
    case "ArcTan"
        method=struct('name',char(name),'solver','PG','penalty','ArcTan');
        grid=config.pg_parameter_grid;
    otherwise
        error('run_duffing_mechanics_benchmark:UnknownMethod', ...
            'Unknown method %s.',name);
end
end

function artifacts=write_artifacts(result,output_root,overwrite)
benchmark_dir=fileparts(mfilename('fullpath'));
if strlength(output_root)==0
    output_root=fullfile(benchmark_dir,'results','duffing_mechanics', ...
        char(result.config.profile));
end
output_root=char(output_root);
if ~exist(output_root,'dir'), mkdir(output_root); end
mat_path=fullfile(output_root,'benchmark_result.mat');
csv_path=fullfile(output_root,'replicate_metrics.csv');
aggregate_path=fullfile(output_root,'aggregate_metrics.csv');
double_well_path=fullfile(output_root,'double_well_metrics.csv');
basin_path=fullfile(output_root,'basin_source_data.csv');
ensemble_path=fullfile(output_root,'ensemble_source_data.csv');
if ~overwrite && any(isfile({mat_path,csv_path,aggregate_path, ...
        double_well_path,basin_path,ensemble_path}))
    error('run_duffing_mechanics_benchmark:ArtifactsExist', ...
        'Refusing to overwrite existing Duffing artifacts.');
end
config=result.config; raw=result.raw; summary=result.summary;
representative=result.representative; xi_true=result.xi_true;
double_well=result.double_well;
save(mat_path,'config','raw','summary','representative','double_well', ...
    'xi_true','-v7.3');
writetable(replicate_table(result),csv_path);
writetable(aggregate_table(result),aggregate_path);
writetable(double_well_table(result),double_well_path);
writetable(basin_source_table(result),basin_path);
writetable(ensemble_source_table(result),ensemble_path);
fig=duffing_mechanics_benchmark_figure(result);
valid=representative.trajectory_complete && ...
    all(isfinite(result.raw.f1),'all') && ...
    all(isfinite(result.raw.coefficient_error),'all') && ...
    result.double_well.representative.topology_valid && ...
    all(result.double_well.topology_valid) && ...
    all(isfinite(result.double_well.basin_agreement));
paths=paperfig.export(fig,'FIG14_duffing_mechanics', ...
    Root=fullfile(output_root,'figures'),Kind="mixed", ...
    Overwrite=overwrite,ValidForExport=valid);
close(fig);
artifacts=struct('Mat',mat_path,'Csv',csv_path,'AggregateCsv',aggregate_path, ...
    'DoubleWellCsv',double_well_path,'BasinSourceCsv',basin_path, ...
    'EnsembleSourceCsv',ensemble_path, ...
    'FigurePdf',paths.Pdf,'FigurePreview',paths.Preview);
end

function output=replicate_table(result)
n_m=numel(result.config.method_names); n_t=result.config.num_trials;
[mi,ti]=ndgrid(1:n_m,1:n_t);
labels=result.config.method_display_names;
output=table(labels(mi(:)).',result.config.trial_seeds(ti(:)).', ...
    result.raw.f1(:),result.raw.exact_support(:), ...
    result.raw.coefficient_error(:),result.raw.solver_time(:), ...
    'VariableNames',{'Method','NoiseSeed','F1','ExactSupport', ...
    'CoefficientError','SolverTime'});
end

function output=aggregate_table(result)
labels=result.config.method_display_names(:);
output=table(labels,result.summary.f1.mean(:),result.summary.f1.ci95(:), ...
    result.summary.exact_support.mean(:), ...
    result.summary.exact_support.lower(:), ...
    result.summary.exact_support.upper(:), ...
    result.summary.coefficient_error.mean(:), ...
    result.summary.coefficient_error.ci95(:), ...
    'VariableNames',{'Method','F1Mean','F1CI95','ExactSupportMean', ...
    'ExactSupportCI95Lower','ExactSupportCI95Upper', ...
    'CoefficientErrorMean','CoefficientErrorCI95'});
end

function output=double_well_table(result)
double_well=result.double_well;
n_trials=result.config.num_trials;
method=repmat(benchmark_method_display_names( ...
    result.config.diagnostic_method),n_trials,1);
output=table(method,result.config.trial_seeds(:), ...
    double_well.topology_valid(:),double_well.basin_agreement(:), ...
    double_well.right_fraction_exact(:), ...
    double_well.right_fraction_identified(:), ...
    abs(double_well.right_fraction_identified(:) ...
    -double_well.right_fraction_exact(:)), ...
    double_well.well_location_error(:),double_well.barrier_error(:), ...
    double_well.classified_fraction_exact(:), ...
    double_well.classified_fraction_identified(:), ...
    double_well.failure_message(:), ...
    'VariableNames',{'Method','NoiseSeed','TopologyValid', ...
    'BasinAgreement','RightFractionExact','RightFractionIdentified', ...
    'RightFractionAbsoluteError','WellLocationError','BarrierError', ...
    'ClassifiedFractionExact','ClassifiedFractionIdentified', ...
    'FailureMessage'});
end

function output=basin_source_table(result)
double_well=result.double_well;
states=double_well.basin_initial_states;
exact=double_well.representative.exact_terminal_well(:);
identified=double_well.representative.identified_terminal_well(:);
n_states=size(states,2);
output=table((1:n_states).',states(1,:).',states(2,:).', ...
    exact,identified,exact~=identified, ...
    'VariableNames',{'InitialConditionId','InitialDisplacement', ...
    'InitialVelocity','ExactTerminalWell','IdentifiedTerminalWell', ...
    'Mismatch'});
end

function output=ensemble_source_table(result)
double_well=result.double_well;
n_trials=result.config.num_trials;
n_draws=size(double_well.ensemble_initial_states,2);
[trial_index,draw_index]=ndgrid(1:n_trials,1:n_draws);
trial_index=trial_index(:);
draw_index=draw_index(:);
states=double_well.ensemble_initial_states;
output=table(trial_index,draw_index, ...
    result.config.trial_seeds(trial_index).', ...
    double_well.ensemble_nominal_index(draw_index).', ...
    states(1,draw_index).',states(2,draw_index).', ...
    double_well.exact_terminal_well(:), ...
    double_well.identified_terminal_well(:), ...
    double_well.exact_terminal_well(:) ...
    ==double_well.identified_terminal_well(:), ...
    'VariableNames',{'Trial','InitialConditionId','NoiseSeed', ...
    'NominalState','InitialDisplacement','InitialVelocity', ...
    'ExactTerminalWell','IdentifiedTerminalWell','MatchedTerminalWell'});
end
