% Burgers' Equation Identification using Weak SINDy (Convolutional)
%
% System: u_t + u*u_x = nu*u_xx
% Rearranged: u_t = -u*u_x + nu*u_xx
%
% This script implements the "Weak SINDy" approach using convolutional weak forms
% to robustly identify the Burgers' equation from noisy data.
% Reference: Messenger, D. A., & Bortz, D. M. (2021). Weak SINDy for partial differential equations.

clear; close all; clc;

scriptRoot = fileparts(mfilename('fullpath'));
packageRoot = fileparts(scriptRoot);
addpath(fullfile(packageRoot, 'src'));
if ~isfile(fullfile(scriptRoot, 'solve_sparse_path.m'))
    error('burgers_example:MissingBenchmarkCode', ...
        'Required experiment functions are unavailable.');
end
addpath(scriptRoot);

%% 1. Generate Data (Burgers' Equation)
disp('Generating data for Burgers'' Equation...');

nu = 0.1;           % Diffusion coefficient
L = 16;             % Domain length
nx = 256;           % Spatial grid points
x = linspace(-L/2, L/2, nx+1); x(end) = [];
dx = x(2) - x(1);

% Time grid
tspan = 0:0.05:10;
dt = tspan(2) - tspan(1);

% Initial Condition (Gaussian)
u0 = exp(-(x+2).^2).';

% Spectral Derivative Operator (for simulation)
k = (2*pi/L) * [0:nx/2-1 -nx/2:-1].';
k2 = k.^2;

% ODE Function (Spectral)
rhs_burgers = @(t,u) real(ifft( -1i*k .* fft(0.5*u.^2) - nu * k2 .* fft(u) ));

% Simulate
options = odeset('RelTol',1e-10, 'AbsTol',1e-10);
[t, U_exact] = ode45(rhs_burgers, tspan, u0, options);
U_exact = U_exact.'; % Size: nx x nt

% Add 10% Gaussian measurement noise.
noise_level = 0.10; % 10% noise (Standard SINDy typically fails >1-5%)
rng(123); % Fix seed
U_noisy = U_exact + noise_level * std(U_exact(:)) * randn(size(U_exact));

disp(['Data generated with ' num2str(noise_level*100) '% noise.']);

%% 2. Weak SINDy Library Construction (Convolutional)
disp('Constructing Weak SINDy library via Convolution...');

% --- Weak SINDy Parameters ---
% m_x, m_t: Support size of test function (half-width)
% Larger support filters more noise but reduces effective resolution
% Burgers shock fronts are sharp, so m_x shouldn't be too large to smear shocks,
% but needs to be large enough for noise.
% Compared to KS, Burgers has simpler dynamics but sharper gradients.
m_x = 40;
m_t = 25;
p = 8;   % Polynomial degree of test function

% Grid for test function
x_grid = (-m_x:m_x) * dx;
t_grid = (-m_t:m_t) * dt;

% Analytical test-function derivatives.
% phi(y) = (1 - (y/R)^2)^p
% dphi(y) = -2*p*y/R^2 * (1 - (y/R)^2)^(p-1)
% d2phi(y) = 2*p/R^2 * (1 - (y/R)^2)^(p-2) *
%            ((2*p-1)*(y/R)^2 - 1)
get_phi = @(y, R, p) (1 - (y/R).^2).^p;
get_dphi = @(y, R, p) -2*p*y/R^2 .* (1 - (y/R).^2).^(p-1);
get_d2phi = @(y, R, p) 2*p/R^2 * (1 - (y/R).^2).^(p-2) .* ...
    ((2*p-1)*(y/R).^2 - 1);

Rx = m_x * dx;
Rt = m_t * dt;

phi_x = get_phi(x_grid, Rx, p);     phi_x = phi_x(:);
d1phi_x = get_dphi(x_grid, Rx, p);  d1phi_x = d1phi_x(:);
d2phi_x = get_d2phi(x_grid, Rx, p); d2phi_x = d2phi_x(:);

phi_t = get_phi(t_grid, Rt, p);     phi_t = phi_t(:);
d1phi_t = get_dphi(t_grid, Rt, p);  d1phi_t = d1phi_t(:);

% --- Prepare Data for Convolution ---
% Pad U_noisy in space (first dimension) because U_noisy is [space x time].
pad_size = m_x;
U_padded = padarray(U_noisy, [pad_size, 0], 'circular', 'both');

% --- Build Library Terms via Convolution ---
% We use conv2 to compute inner products
% Feature: f(u) -> Weak form: <f(u), psi>
% Derivative feature: D^a f(u) -> Weak form: (-1)^|a| <f(u), D^a psi>

% Define kernel matrices as [space x time], matching U_noisy.
K_00 = phi_x * phi_t';         % For u, u^2
K_t  = phi_x * d1phi_t';       % For u_t
K_x  = d1phi_x * phi_t';       % For u_x
K_xx = d2phi_x * phi_t';       % For u_xx

% Compute Feature Vectors
disp('Calculating convolutional features...');

% 1. Target: u_t (Weak form: -<u, psi_t>)
B_mat = conv2(U_padded, K_t, 'valid');

% 2. Candidate: u_x (Weak form: -<u, psi_x>)
G_ux = conv2(U_padded, K_x, 'valid');

% 3. Candidate: u_xx (Weak form: <u, psi_xx>)
G_uxx = conv2(U_padded, K_xx, 'valid');

% 4. Candidate: u u_x = 0.5 (u^2)_x (Weak form: -<0.5 u^2, psi_x>)
G_uux = 0.5 * conv2(U_padded.^2, K_x, 'valid');

% 5. Candidate: u
G_u = conv2(U_padded, K_00, 'valid');

% 6. Candidate: u^2
G_u2 = conv2(U_padded.^2, K_00, 'valid');

% Flatten to vectors
b_total = B_mat(:);
A_total = [G_ux(:), G_uxx(:), G_uux(:), G_u(:), G_u2(:)];

feature_names = {'u_x', 'u_{xx}', 'u u_x', 'u', 'u^2'};

%% 3. Solve with the fixed-step complete-candidate proximal path
disp('Solving the fixed-step ArcTan path with common BIC selection...');

mu_seq = logspace(-4, -1, 9);
MAX_ITER = 3000;
REL_TOL = 1e-6;
STEP_SAFETY = 0.95;
SUPPORT_TOLERANCE = 1e-2;
method = struct('name', 'ArcTan', 'solver', 'PG', 'penalty', 'ArcTan');

solverResult = solve_sparse_path(A_total, b_total, method, mu_seq, ...
    max_iter=MAX_ITER, rel_tol=REL_TOL, step_safety=STEP_SAFETY, ...
    debias=true, zero_tolerance=SUPPORT_TOLERANCE);
Xi_final = solverResult.xi;
best_mu = solverResult.selected_parameter;
selectedConverged = solverResult.converged(solverResult.selected_index);
selectedIterations = solverResult.iterations(solverResult.selected_index);
fprintf(['Selected mu: %.6g; BIC: %.6g; iterations: %d; ' ...
    'converged: %d\n'], best_mu, ...
    solverResult.bic(solverResult.selected_index), selectedIterations, ...
    selectedConverged);

coefficientTruth = [0; 0.1; -1; 0; 0];
activeCoefficientIndex = [2, 3];
inactiveCoefficientIndex = [1, 4, 5];
coefficientCheck = all(abs(Xi_final(activeCoefficientIndex) - ...
    coefficientTruth(activeCoefficientIndex)) <= 0.05) && ...
    all(abs(Xi_final(inactiveCoefficientIndex)) < SUPPORT_TOLERANCE);

%% 4. Analysis
disp(' ');
disp('Identification Results (Weak SINDy - Burgers):');
fprintf('%-20s %-10s\n', 'Term', 'Coeff');
fprintf('------------------------------\n');
for i = 1:length(Xi_final)
    if abs(Xi_final(i)) > 1e-2
        fprintf('%-20s %.4f\n', feature_names{i}, Xi_final(i));
    end
end

disp(' ');
disp('Expected (Burgers): u_t = 0.1 u_{xx} - u u_x');
disp('u_{xx}      :  0.1000');
disp('u u_x       : -1.0000');

%% 5. Validation: Simulate Identified System
disp('Simulating identified system...');

% Construct RHS from identified coefficients
% Xi corresponds to: [u_x, u_xx, u u_x, u, u^2]
coeffs = struct();
coeffs.ux = Xi_final(1);
coeffs.uxx = Xi_final(2);
coeffs.uux = Xi_final(3);
coeffs.u = Xi_final(4);
coeffs.u2 = Xi_final(5);

rhs_identified = @(t, u) compute_identified_dynamics_burgers(u, k, coeffs);

opts_sim = odeset('RelTol', 1e-4, 'AbsTol', 1e-4);
try
    tic;
    [t_id, U_id] = ode45(rhs_identified, tspan, u0, opts_sim);
    simulationReachedEnd = ~isempty(t_id) && isfinite(t_id(end)) && ...
        abs(t_id(end) - tspan(end)) <= max(1e-8, 1e-8 * abs(tspan(end)));
    toc;
    U_id = U_id.';
catch ME
    simulationReachedEnd = false;
    warning(ME.identifier, '%s', ME.message);
    U_id = zeros(nx, length(tspan));
    t_id = tspan;
end

% Interpolate if needed
if length(t_id) ~= length(tspan)
    U_id = interp1(t_id, U_id.', tspan, 'linear', 'extrap').';
    t_id = tspan;
end

weakResidualRelativeL2 = norm(b_total - A_total * Xi_final) / norm(b_total);
coefficientRelativeL2 = norm(Xi_final - coefficientTruth) / ...
    norm(coefficientTruth);
fieldRelativeFro = norm(U_exact - U_id, 'fro') / norm(U_exact, 'fro');
metrics = struct( ...
    'NoiseFraction', noise_level, ...
    'SelectedParameter', best_mu, ...
    'SelectedBIC', solverResult.bic(solverResult.selected_index), ...
    'SelectedIterations', selectedIterations, ...
    'SelectedConverged', selectedConverged, ...
    'CoefficientRelativeL2', coefficientRelativeL2, ...
    'WeakResidualRelativeL2', weakResidualRelativeL2, ...
    'FieldRelativeFro', fieldRelativeFro, ...
    'SimulationReachedEnd', simulationReachedEnd, ...
    'CoefficientCheck', coefficientCheck);

fprintf('Coefficient relative L2: %.6g\n', coefficientRelativeL2);
fprintf('Weak residual relative L2: %.6g\n', weakResidualRelativeL2);
fprintf('Field relative Frobenius error: %.6g\n', fieldRelativeFro);

%% 6. Visualization
fieldLim = [min(U_exact(:)), max(U_exact(:))];
fieldMap = paperfig.sequentialMap(256, "field");
errorMap = paperfig.sequentialMap(256, "error");
truthVisual = paperfig.methodStyle("Ground truth");
identifiedVisual = paperfig.methodStyle("Weak SINDy");
f_burgers = paperfig.create('double', 'HeightMm', 125, ...
    'Name', 'Burgers weak SINDy');
layout = tiledlayout(f_burgers, 2, 3, ...
    'TileSpacing', 'compact', 'Padding', 'compact');
axBurgers = gobjects(1, 5);

% 1. True Solution
axBurgers(1) = nexttile(layout);
imagesc(axBurgers(1), t, x, U_exact);
title(axBurgers(1), 'Reference');
xlabel(axBurgers(1), 'Time');
ylabel(axBurgers(1), 'Space');
clim(axBurgers(1), fieldLim);
colormap(axBurgers(1), fieldMap);

% 2. Identified Solution
axBurgers(2) = nexttile(layout);
imagesc(axBurgers(2), t_id, x, U_id);
title(axBurgers(2), 'Identified');
xlabel(axBurgers(2), 'Time');
ylabel(axBurgers(2), 'Space');
clim(axBurgers(2), fieldLim);
colormap(axBurgers(2), fieldMap);
cbField = colorbar(axBurgers(2));
cbField.Label.String = 'u';
cbField.Label.FontSize = 8;
set(cbField, 'FontName', 'Arial', 'FontSize', 7);

% 3. Error
axBurgers(3) = nexttile(layout);
error_u = abs(U_exact - U_id);
imagesc(axBurgers(3), t, x, error_u);
errorMax = max(error_u(:));
if isfinite(errorMax) && errorMax > 0
    clim(axBurgers(3), [0, errorMax]);
end
title(axBurgers(3), 'Absolute error');
xlabel(axBurgers(3), 'Time');
ylabel(axBurgers(3), 'Space');
colormap(axBurgers(3), errorMap);
cbError = colorbar(axBurgers(3));
cbError.Label.String = '|u-u_{id}|';
cbError.Label.FontSize = 8;
set(cbError, 'FontName', 'Arial', 'FontSize', 7);

% 4. Weak Form Fit
axBurgers(4) = nexttile(layout);
residual = b_total - A_total * Xi_final;
plot(axBurgers(4), b_total, A_total * Xi_final, 'k.', ...
    'MarkerSize', 1);
hold(axBurgers(4), 'on');
plot(axBurgers(4), [min(b_total) max(b_total)], ...
    [min(b_total) max(b_total)], ...
    'Color', truthVisual.Color, 'LineStyle', '--', ...
    'LineWidth', truthVisual.LineWidth);
title(axBurgers(4), 'Weak-form fit');
xlabel(axBurgers(4), 'Weak derivative, b');
ylabel(axBurgers(4), 'Reconstruction, A\xi');

% 5. Profile Comparison
axBurgers(5) = nexttile(layout, [1 2]);
hold(axBurgers(5), 'on');
plot_times = [0, 2, 5, 8];
colors = lines(length(plot_times));
for i = 1:length(plot_times)
    [~, t_idx] = min(abs(t - plot_times(i)));
    plot(axBurgers(5), x, U_exact(:, t_idx), ...
        'Color', colors(i,:), 'LineStyle', truthVisual.LineStyle, ...
        'LineWidth', truthVisual.LineWidth, ...
        'DisplayName', ['Reference t=' num2str(plot_times(i))]);
    if t_idx <= size(U_id, 2)
        plot(axBurgers(5), x, U_id(:, t_idx), ...
            'Color', colors(i,:), ...
            'LineStyle', identifiedVisual.LineStyle, ...
            'LineWidth', identifiedVisual.LineWidth, ...
            'DisplayName', ['Identified t=' num2str(plot_times(i))]);
    end
end
legend(axBurgers(5), 'Location', 'best', 'Box', 'off', 'FontSize', 7);
title(axBurgers(5), 'Profiles');
xlabel(axBurgers(5), 'x');
ylabel(axBurgers(5), 'u');
hold(axBurgers(5), 'off');

paperfig.applyAxes(axBurgers);
grid(axBurgers(4), 'on');
grid(axBurgers(5), 'on');
paperfig.labelPanels(axBurgers);

% Export
validForExport = selectedConverged && coefficientCheck && ...
    simulationReachedEnd && ...
    isequal(size(U_exact), size(U_id)) && ...
    all(isfinite(U_exact), 'all') && all(isfinite(U_id), 'all');

sourceDataDirectory = fullfile(packageRoot, 'output', 'source_data');
if validForExport && ~exist(sourceDataDirectory, 'dir')
    mkdir(sourceDataDirectory);
end
if validForExport
    sourceDataPath = fullfile(sourceDataDirectory, ...
        'burgers_source_data.mat');
    save(sourceDataPath, 'x', 't', 'U_exact', 'U_noisy', 'U_id', ...
        'feature_names', 'coefficientTruth', 'Xi_final', 'mu_seq', ...
        'solverResult', 'metrics');
end
paperfig.export(f_burgers, 'FIG10_burgers', 'Kind', 'mixed', ...
    'ValidForExport', validForExport, ...
    'Overwrite', paperfig.generatedOverwrite());

%% Helper Function for Dynamics
function ut = compute_identified_dynamics_burgers(u, k, c)
    u_hat = fft(u);

    % Compute terms spectrally
    term_ux = real(ifft(1i * k .* u_hat));
    term_uxx = real(ifft(-k.^2 .* u_hat));
    term_u = u;
    term_u2 = u.^2;
    term_uux = u .* term_ux;

    % Combine
    ut = c.ux * term_ux + ...
         c.uxx * term_uxx + ...
         c.uux * term_uux + ...
         c.u * term_u + ...
         c.u2 * term_u2;
end
