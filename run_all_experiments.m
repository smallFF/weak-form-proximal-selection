function run = run_all_experiments(options)
%RUN_ALL_EXPERIMENTS Execute all dispatched experiments.

arguments
    options.OutputRoot (1,1) string = ""
    options.WriteArtifacts (1,1) logical = true
end

run = run_experiment("all", Profile="quick", ...
    OutputRoot=options.OutputRoot, ...
    WriteArtifacts=options.WriteArtifacts, Execute=true);
end
