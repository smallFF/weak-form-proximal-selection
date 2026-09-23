function run = run_experiment(selection, options)
%RUN_EXPERIMENT Execute one or more reproducible numerical studies.
%
% run_experiment("all", Execute=false) returns an execution plan.
% Full-profile artifact generation requires an explicit new OutputRoot.

arguments
    selection (1,:) string = "all"
    options.Profile (1,1) string ...
        {mustBeMember(options.Profile, ["quick", "full"])} = "quick"
    options.OutputRoot (1,1) string = ""
    options.WriteArtifacts (1,1) logical = true
    options.Execute (1,1) logical = true
end

packageRoot = setup_paths();
catalog = experiment_catalog();
supported = catalog.ID(catalog.Dispatched).';
selected = lower(selection);
if any(selected == "all")
    if numel(selected) ~= 1
        error('run_experiment:AllWithExplicitIDs', ...
            'Use "all" alone or provide explicit experiment identifiers.');
    end
    selected = supported;
elseif any(~ismember(selected, supported))
    invalid = selected(~ismember(selected, supported));
    error('run_experiment:UnknownExperiment', ...
        'Unsupported experiment identifier: %s.', strjoin(invalid, ', '));
end
if numel(unique(selected)) ~= numel(selected)
    error('run_experiment:DuplicateExperiment', ...
        'Experiment identifiers must be unique.');
end

outputRoot = options.OutputRoot;
if options.WriteArtifacts && strlength(outputRoot) == 0
    if options.Profile == "full"
        error('run_experiment:FullOutputRequired', ...
            'Full-profile runs require an explicit new OutputRoot.');
    end
    outputRoot = string(tempname);
end

run = struct('package_root', string(packageRoot), ...
    'profile', options.Profile, 'experiment_ids', selected, ...
    'output_root', outputRoot, 'write_artifacts', options.WriteArtifacts, ...
    'executed', options.Execute, 'results', struct());
if ~options.Execute
    return
end

duffingResult = [];
for identifier = selected
    experimentOutput = "";
    if options.WriteArtifacts
        experimentOutput = fullfile(outputRoot, identifier);
    end
    switch identifier
        case "lorenz96-recovery"
            config = lorenz96_benchmark_config(options.Profile);
            result = run_lorenz96_unified_benchmark(config, ...
                WriteArtifacts=options.WriteArtifacts, ...
                OutputRoot=experimentOutput, Overwrite=false);
        case "solver-comparison"
            config = lorenz96_benchmark_config(options.Profile);
            result = run_solver_bridge(config, ...
                WriteArtifacts=options.WriteArtifacts, ...
                OutputRoot=experimentOutput, Overwrite=false);
        case "pde-recovery"
            config = pde_repeated_benchmark_config(options.Profile);
            result = run_pde_repeated_benchmark(config, ...
                WriteArtifacts=options.WriteArtifacts, ...
                OutputRoot=experimentOutput, Overwrite=false);
        case "duffing-mechanics"
            config = duffing_mechanics_benchmark_config(options.Profile);
            result = run_duffing_mechanics_benchmark(config, ...
                WriteArtifacts=options.WriteArtifacts, ...
                OutputRoot=experimentOutput, Overwrite=false);
            duffingResult = result;
        case "scalar-proximal-selection"
            if options.Profile == "quick"
                result = scalar_prox_candidate_analysis( ...
                    EtaGrid=linspace(0.1, 3, 21), ...
                    RhoGrid=linspace(0, 4, 31), ...
                    WriteArtifacts=options.WriteArtifacts, ...
                    OutputRoot=experimentOutput, Overwrite=false);
            else
                result = scalar_prox_candidate_analysis( ...
                    WriteArtifacts=options.WriteArtifacts, ...
                    OutputRoot=experimentOutput, Overwrite=false);
            end
        case "lorenz96-overcomplete"
            config = lorenz96_overcomplete_config(options.Profile);
            if options.Profile == "full"
                config.max_iter = 100000;
            end
            result = run_lorenz96_overcomplete_benchmark(config, ...
                WriteArtifacts=options.WriteArtifacts, ...
                OutputRoot=experimentOutput, Overwrite=false);
        case "duffing-separatrix"
            if isempty(duffingResult)
                config = duffing_mechanics_benchmark_config(options.Profile);
                duffingResult = run_duffing_mechanics_benchmark(config, ...
                    WriteArtifacts=false, Overwrite=false);
            end
            separatrixResult = duffingResult;
            if options.Profile == "full"
                separatrixResult = refine_duffing_basin_result(duffingResult);
            end
            result = duffing_separatrix_margin_analysis(separatrixResult, ...
                WriteArtifacts=options.WriteArtifacts, ...
                OutputRoot=experimentOutput, Overwrite=false);
        case "lorenz96-dynamics"
            config = lorenz96_dynamics_benchmark_config(options.Profile);
            result = run_lorenz96_dynamics_benchmark(config, ...
                WriteArtifacts=options.WriteArtifacts, ...
                OutputRoot=experimentOutput, Overwrite=false);
    end
    field = matlab.lang.makeValidName(identifier, 'ReplacementStyle', 'delete');
    run.results.(field) = result;
end
end
