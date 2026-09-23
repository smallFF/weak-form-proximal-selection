function packageRoot = setup_paths()
%SETUP_PATHS Add the public package paths required by the experiments.

packageRoot = fileparts(mfilename('fullpath'));
requiredDirectories = ["src", "experiments", "reference_results"];
requiredFiles = ["experiment_catalog.m", "run_experiment.m"];

for directory = requiredDirectories
    target = fullfile(packageRoot, directory);
    if ~isfolder(target)
        error('setup_paths:MissingDirectory', ...
            'Required package directory is missing: %s', target);
    end
end
for file = requiredFiles
    target = fullfile(packageRoot, file);
    if ~isfile(target)
        error('setup_paths:MissingFile', ...
            'Required package file is missing: %s', target);
    end
end

addpath(packageRoot);
addpath(fullfile(packageRoot, 'src'));
addpath(fullfile(packageRoot, 'experiments'));
end
