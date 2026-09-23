%% Run the focused public verification suite
packageRoot = fileparts(mfilename('fullpath'));
setup_paths();

originalVisibility = get(groot, 'defaultFigureVisible');
cleanupVisibility = onCleanup(@() set(groot, ...
    'defaultFigureVisible', originalVisibility));
set(groot, 'defaultFigureVisible', 'off');

testFiles = ["test_core_methods.m", ...
    "test_model_scoring.m", ...
    "test_scalar_figure_geometry.m", ...
    "test_experiment_contracts.m", ...
    "test_manuscript_consistency.m", ...
    "test_smoke_reproduction.m"];
suite = matlab.unittest.Test.empty;
for testFile = testFiles
    suite = [suite, testsuite(fullfile(packageRoot, 'tests', testFile))]; %#ok<AGROW>
end
results = run(suite);
disp(table(results));
assertSuccess(results);
