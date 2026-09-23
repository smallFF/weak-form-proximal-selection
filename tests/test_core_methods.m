function tests = test_core_methods
%TEST_CORE_METHODS Focused checks for the manuscript's numerical methods.

tests = functiontests(localfunctions);
end

function setupOnce(testCase)
packageRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(packageRoot);
resolvedRoot = setup_paths();
assert(strcmp(resolvedRoot, packageRoot));
testCase.TestData.PackageRoot = packageRoot;
end

function testWeakFormConstructionIsDeterministicAndFinite(testCase)
time = (0:0.01:2).';
states = [sin(time), cos(time)];
options = struct('phi_power', 4, 'tau', 0.10, ...
    'center_mode', 'uniform', 'overlap_frac', 0.5, ...
    'num_centers', 12, 'smoothing_window', 0);

first = SparseIdentification_IntegralForm(time, states);
first.getLibrary_WeakFormConv(2, options);
second = SparseIdentification_IntegralForm(time, states);
second.getLibrary_WeakFormConv(2, options);

verifySize(testCase, first.b, [12, 2]);
verifyEqual(testCase, size(first.A, 1), 12);
verifyEqual(testCase, size(first.A, 2), numel(first.Charset));
verifyTrue(testCase, all(isfinite(first.A), 'all'));
verifyTrue(testCase, all(isfinite(first.b), 'all'));
verifyEqual(testCase, first.A, second.A, 'AbsTol', 1e-14);
verifyEqual(testCase, first.b, second.b, 'AbsTol', 1e-14);
verifyEqual(testCase, first.Charset, second.Charset);
end

function testWeakFormLinearDerivativeHasCorrectSignAndScale(testCase)
time = (0:0.001:1).';
model = SparseIdentification_IntegralForm(time, time);
options = struct('phi_power', 4, 'tau', 0.10, ...
    'center_mode', 'uniform', 'num_centers', 7, ...
    'smoothing_window', 0);
model.getLibrary_WeakFormConv(1, options);
constantIndex = find(strcmp(model.Charset, '1'), 1);
estimatedDerivative = model.b ./ model.A(:, constantIndex);

verifyNotEmpty(testCase, constantIndex);
verifyEqual(testCase, estimatedDerivative, ones(size(estimatedDerivative)), ...
    'AbsTol', 2e-3);
end

function testGlobalProxMatchesScalarRootEnumeration(testCase)
values = reshape(linspace(-3, 3, 31), [31, 1]);
penalties = {'L0', 'L1', 'L1/2', 'Log', 'Rat', 'ArcTan', 'S-ArcTan'};
etas = [1e-3, 0.03, 0.4];

for penaltyIndex = 1:numel(penalties)
    for eta = etas
        actual = prox_nonconvex_global(values, eta, penalties{penaltyIndex});
        expected = arrayfun(@(value) scalarReferenceProx( ...
            value, eta, penalties{penaltyIndex}), values);
        verifyEqual(testCase, actual, expected, 'AbsTol', 2e-10, ...
            sprintf('%s prox differs at eta=%g.', ...
            penalties{penaltyIndex}, eta));
    end
end
end

function testCompleteCandidateSelectionRecordsScreeningFailure(testCase)
analysis = scalar_prox_candidate_analysis(Penalties="Log", ...
    EtaGrid=2, RhoGrid=2, WriteArtifacts=false);

verifyEqual(testCase, height(analysis.points), 1);
verifyEqual(testCase, analysis.points.GlobalUpdate, 1, 'AbsTol', 1e-12);
verifyEqual(testCase, analysis.points.ScreenedUpdate, 0, 'AbsTol', 1e-12);
verifyTrue(testCase, analysis.points.Disagreement);
verifyGreaterThan(testCase, analysis.points.ObjectiveGap, 0);
end

function testCertifiedFixedStepObjectiveIsMonotone(testCase)
designMatrix = [1, 0.2, 0; 0.1, 1, 0.3; ...
    0, 0.2, 1; 1, -0.3, 0.2];
response = [1; -0.5; 0.25; 0.8];
[~, info] = PG_Nonconvex_Certified( ...
    designMatrix, response, 0.03, 'ArcTan', ...
    max_iter=500, rel_tol=1e-10, step_safety=0.95, ...
    store_history=true);
tolerance = 1e-11 * max(1, max(abs(info.objective)));

verifyLessThanOrEqual(testCase, max(diff(info.objective)), tolerance);
verifyTrue(testCase, all(isfinite(info.objective)));
verifyNumElements(testCase, info.relative_change, info.iterations);
verifyTrue(testCase, all(isfinite(info.relative_change)));
end

function testSupportMetricsPreserveFalsePositivesAndNegatives(testCase)
metrics = evaluate_sparse_model([1; 0; 0.2; 0], ...
    [1; 2; 0; 0], 1e-8);

verifyEqual(testCase, metrics.tp, 1);
verifyEqual(testCase, metrics.fp, 1);
verifyEqual(testCase, metrics.fn, 1);
verifyFalse(testCase, metrics.exact_support);
verifyEqual(testCase, metrics.precision, 0.5, 'AbsTol', 1e-12);
verifyEqual(testCase, metrics.recall, 0.5, 'AbsTol', 1e-12);
verifyEqual(testCase, metrics.f1, 0.5, 'AbsTol', 1e-12);
verifyError(testCase, ...
    @() evaluate_sparse_model([1; 0], [1; 0; 0], 1e-8), ...
    'evaluate_sparse_model:SizeMismatch');
end

function testSupplementaryScalarFiguresUseSolverMaps(testCase)
result = penalty_proximal_map_figures(WriteArtifacts=false, Visible="off");
cleanup = onCleanup(@() close([result.penalty_figure, ...
    result.proximal_figure])); %#ok<NASGU>

verifyEqual(testCase, result.eta, 1);
verifyEqual(testCase, result.input([1, end]), [-8; 8], 'AbsTol', eps);
verifyEqual(testCase, numel(findall(result.penalty_figure, 'Type', 'axes')), 4);
verifyEqual(testCase, numel(findall(result.proximal_figure, 'Type', 'axes')), 4);
verifyEqual(testCase, numel(findall(result.penalty_figure, 'Type', 'line')), 13);
verifyEqual(testCase, numel(findall(result.proximal_figure, 'Type', 'line')), 13);
end

function y = scalarReferenceProx(value, eta, penalty)
radius = abs(value);
switch penalty
    case 'L0'
        candidates = [0; radius];
    case 'L1'
        candidates = max(radius - eta, 0);
    case 'L1/2'
        rootsValue = roots([1, 0, -radius, eta/2]);
        rootsValue = real(rootsValue( ...
            abs(imag(rootsValue)) <= 1e-10 & real(rootsValue) >= 0));
        candidates = [0; rootsValue(:).^2];
    case 'Log'
        candidates = [0; scalarNonnegativeRoots( ...
            [1, 1-radius, eta-radius])];
    case 'Rat'
        candidates = [0; scalarNonnegativeRoots( ...
            [1, 4-radius, 4*(1-radius), 4*(eta-radius)])];
    case 'ArcTan'
        candidates = [0; scalarNonnegativeRoots( ...
            [1, 1-radius, 1-radius, eta-radius])];
    case 'S-ArcTan'
        candidates = [0; scalarNonnegativeRoots( ...
            [1, -radius, 1, eta-radius])];
end
candidates = unique(max(real(candidates(:)), 0));
objective = 0.5 * (candidates-radius).^2;
for index = 1:numel(candidates)
    objective(index) = objective(index) + eta * ...
        nonconvex_penalty_value(candidates(index), penalty);
end
minimum = min(objective);
tied = find(abs(objective-minimum) <= 1e-12*(1+abs(minimum)));
[~, localIndex] = min(candidates(tied));
y = sign(value) * candidates(tied(localIndex));
end

function values = scalarNonnegativeRoots(coefficients)
rootsValue = roots(coefficients);
values = real(rootsValue( ...
    abs(imag(rootsValue)) <= 1e-10 & real(rootsValue) >= 0));
end
