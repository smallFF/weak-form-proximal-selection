% Kuramoto-Sivashinsky (KS) Equation Identification using Weak SINDy (Convolutional)
%
% System: u_t + u*u_x + u_xx + u_xxxx = 0
% Rearranged: u_t = -u*u_x - u_xx - u_xxxx
%
% This script implements the "Weak SINDy" approach using convolutional weak forms
% to robustly identify the KS equation from noisy data.
% Reference: Messenger, D. A., & Bortz, D. M. (2021). Weak SINDy for partial differential equations.

clear; close all; clc;

scriptRoot = fileparts(mfilename('fullpath'));
packageRoot = fileparts(scriptRoot);
addpath(fullfile(packageRoot, 'src'));
if ~isfile(fullfile(scriptRoot, 'solve_sparse_path.m'))
    error('kuramoto_sivashinsky_example:MissingBenchmarkCode', ...
        'Required experiment functions are unavailable.');
end
addpath(scriptRoot);

%% 1. Generate Data (KS Equation using Spectral Method)
disp('Generating data for KS Equation...');

Lx = 32 * pi;
Nx = 256;
x = (Lx/Nx) * (0:Nx-1)';

% Wavenumbers
k = [0:Nx/2-1 0 -Nx/2+1:-1]' * (2*pi/Lx);
k2 = k.^2;
k4 = k.^4;

% Initial Condition: Cosine waves + noise
u0 = cos(x/16) .* (1 + sin(x/16));

% Time integration parameters
dt = 0.25;
tspan = 0:dt:100;
N_t = length(tspan);

% Integrating using ETDRK4 for stability
L_op = k2 - k4;
fnl = @(u) -0.5 * real(ifft( 1i*k .* fft(u.^2) )); % -u u_x = -1/2 (u^2)_x

E = exp(dt * L_op);
E2 = exp(dt * L_op / 2);
M = 16;
r = exp(1i * pi * ((1:M) - 0.5) / M);
LR = dt * L_op(:, ones(M, 1)) + r(ones(Nx, 1), :);
Q = dt * real(mean((exp(LR/2) - 1) ./ LR, 2));
f1 = dt * real(mean((-4 - LR + exp(LR) .* (4 - 3*LR + LR.^2)) ./ LR.^3, 2));
f2 = dt * real(mean((2 + LR + exp(LR) .* (-2 + LR)) ./ LR.^3, 2));
f3 = dt * real(mean((-4 - 3*LR - LR.^2 + exp(LR) .* (4 - LR)) ./ LR.^3, 2));

% Time-stepping loop
U_exact = zeros(Nx, N_t);
U_exact(:, 1) = u0;
u = u0;
g = -0.5i * k;

for n = 1:N_t-1
    Nu = g .* fft(u.^2);
    a = E2 .* fft(u) + Q .* Nu;
    Na = g .* fft(real(ifft(a)).^2);
    b = E2 .* fft(u) + Q .* Na;
    Nb = g .* fft(real(ifft(b)).^2);
    c = E2 .* a + Q .* (2*Nb - Nu);
    Nc = g .* fft(real(ifft(c)).^2);
    u_hat = E .* fft(u) + f1 .* Nu + 2*f2 .* (Na + Nb) + f3 .* Nc;
    u = real(ifft(u_hat));
    U_exact(:, n+1) = u;
end

% Transpose to [Time x Space]
U_exact = U_exact.';
t = tspan';

% Add 10% Gaussian measurement noise.
noise_level = 0.1;
rng(123); % Fix seed for reproducibility
U_noisy = U_exact + noise_level * std(U_exact(:)) * randn(size(U_exact));

disp(['Data generated with ' num2str(noise_level*100) '% noise.']);

%% 2. Weak SINDy Library Construction (Convolutional)
disp('Constructing Weak SINDy library via Convolution...');

% --- Weak SINDy Parameters ---
% m_x, m_t: Support size of test function (half-width)
% Larger support filters more noise but reduces effective resolution
% Use a wider compact support to stabilize weak moments at 10% noise.
m_x = 28;
m_t = 20;
p = 8;   % Polynomial degree of test function

dx = x(2) - x(1);
% dt is already defined

% Grid for test function
x_grid = (-m_x:m_x) * dx;
t_grid = (-m_t:m_t) * dt;

% Construct Test Function: phi(x,t) = phi_x(x) * phi_t(t)
% phi_x(x) = (1 - (x/X)^2)^p
% phi_t(t) = (1 - (t/T)^2)^p
% We need derivatives of phi for integration by parts

% Evaluate the compact polynomial and its exact physical-coordinate
% derivatives. This avoids amplifying boundary and truncation error through
% repeated finite differences, especially for the fourth derivative.
[phi_x_val, phi_x_derivatives] = compactPolynomialTestFunction( ...
    x_grid, m_x, dx, p, 4);
d1phi_x = phi_x_derivatives(2, :);
d2phi_x = phi_x_derivatives(3, :);
d3phi_x = phi_x_derivatives(4, :);
d4phi_x = phi_x_derivatives(5, :);

[phi_t_val, phi_t_derivatives] = compactPolynomialTestFunction( ...
    t_grid, m_t, dt, p, 1);
d1phi_t = phi_t_derivatives(2, :);

% --- Prepare Data for Convolution ---
% Pad U_noisy in Space (Periodic) to avoid losing spatial points
pad_size = m_x;
U_padded = padarray(U_noisy, [0, pad_size], 'circular', 'both');

% --- Build Library Terms via Convolution ---
% We use conv2 to compute inner products
% Feature: f(u) -> Weak form: <f(u), psi>
% Derivative feature: D^a f(u) -> Weak form: (-1)^|a| <f(u), D^a psi>

% Note on kernels:
% conv2(A, K) flips K.
% To compute <A, B> = sum(A .* B), we want conv2(A, rot90(B,2)).
% Our test functions phi(x) are symmetric (even), so flip(phi_x) = phi_x.
% Derivatives:
% phi' is odd. flip(phi') = -phi'.
% phi'' is even. flip(phi'') = phi''.
% phi''' is odd. flip(phi''') = -phi'''.
% phi'''' is even. flip(phi'''') = phi''''.
%
% Weak derivative formula: <u_x, psi> = -<u, psi_x>.
% Using conv2(u, psi_x):
% Since psi_x is odd, conv2 uses -psi_x.
% Result = <u, -psi_x> = -<u, psi_x>.
% Exactly matches the weak derivative!
%
% General rule: conv2(u, D^k psi) computes the k-th weak derivative <D^k u, psi>.
% So we just convolve U with the derivative of the test function.

% Define Kernel Matrices (Time x Space)
% K = phi_t' * phi_x
K_00 = phi_t_val' * phi_x_val;         % For u, u^2, etc.
K_t  = d1phi_t' * phi_x_val;           % For u_t
K_x  = phi_t_val' * d1phi_x;           % For u_x
K_xx = phi_t_val' * d2phi_x;           % For u_xx
K_xxx = phi_t_val' * d3phi_x;          % For u_xxx
K_xxxx = phi_t_val' * d4phi_x;         % For u_xxxx

% Compute Feature Vectors
disp('Calculating convolutional features...');

% 1. Target: u_t
B_mat = conv2(U_padded, K_t, 'valid');

% 2. Candidate: u_x
G_ux = conv2(U_padded, K_x, 'valid');

% 3. Candidate: u_xx
G_uxx = conv2(U_padded, K_xx, 'valid');

% 4. Candidate: u_xxx
G_uxxx = conv2(U_padded, K_xxx, 'valid');

% 5. Candidate: u_xxxx
G_uxxxx = conv2(U_padded, K_xxxx, 'valid');

% 6. Candidate: u u_x = 0.5 (u^2)_x
% Weak form: <0.5 (u^2)_x, psi> -> conv2(0.5*U^2, K_x)
G_uux = conv2(0.5 * U_padded.^2, K_x, 'valid');

% 7. Candidate: u
G_u = conv2(U_padded, K_00, 'valid');

% 8. Candidate: u^2
G_u2 = conv2(U_padded.^2, K_00, 'valid');

% Flatten to vectors
b = B_mat(:);
A = [G_ux(:), G_uxx(:), G_uxxx(:), G_uxxxx(:), G_uux(:), G_u(:), G_u2(:)];

feature_names = {'u_x', 'u_{xx}', 'u_{xxx}', 'u_{xxxx}', 'u u_x', 'u', 'u^2'};

%% 3. Solve with the fixed-step complete-candidate proximal path
disp('Solving the fixed-step ArcTan path with common BIC selection...');

mu_seq = logspace(-4, -1, 9);
MAX_ITER = 3000;
REL_TOL = 1e-6;
STEP_SAFETY = 0.95;
SUPPORT_TOLERANCE = 1e-2;
method = struct('name', 'ArcTan', 'solver', 'PG', 'penalty', 'ArcTan');

solverResult = solve_sparse_path(A, b, method, mu_seq, ...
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

coefficientTruth = [0; -1; 0; -1; -1; 0; 0];
activeCoefficientIndex = [2, 4, 5];
inactiveCoefficientIndex = [1, 3, 6, 7];
coefficientCheck = all(abs(Xi_final(activeCoefficientIndex) + 1) <= 0.05) && ...
    all(abs(Xi_final(inactiveCoefficientIndex)) < SUPPORT_TOLERANCE);

%% 4. Analysis
disp(' ');
disp('Identification Results (Weak SINDy):');
fprintf('%-20s %-10s\n', 'Term', 'Coeff');
fprintf('------------------------------\n');
for i = 1:length(Xi_final)
    if abs(Xi_final(i)) > 1e-2
        fprintf('%-20s %.4f\n', feature_names{i}, Xi_final(i));
    end
end

disp(' ');
disp('Expected (KS): u_t = -u_{xx} - u_{xxxx} - u u_x');
disp('u_{xx}      : -1.0000');
disp('u_{xxxx}    : -1.0000');
disp('u u_x       : -1.0000');

%% 5. Validation: Simulate Identified System
disp('Simulating identified system...');

% Construct RHS from identified coefficients
% We need to map the "Weak" features back to "Strong" operators for simulation
% Xi corresponds to: [u_x, u_xx, u_xxx, u_xxxx, u u_x, u, u^2]
coeffs = struct();
coeffs.ux = Xi_final(1);
coeffs.uxx = Xi_final(2);
coeffs.uxxx = Xi_final(3);
coeffs.uxxxx = Xi_final(4);
coeffs.uux = Xi_final(5);
coeffs.u = Xi_final(6);
coeffs.u2 = Xi_final(7);

rhs_identified = @(t, u) compute_identified_dynamics_ks(u, k, coeffs);

opts_sim = odeset('RelTol', 1e-4, 'AbsTol', 1e-4);
try
    tic;
    [t_id, U_id] = ode15s(rhs_identified, tspan, u0, opts_sim);
    simulationReachedEnd = ~isempty(t_id) && isfinite(t_id(end)) && ...
        abs(t_id(end) - tspan(end)) <= max(1e-8, 1e-8 * abs(tspan(end)));
    toc;
catch ME
    simulationReachedEnd = false;
    warning(ME.identifier, 'Simulation failed: %s', ME.message);
    U_id = zeros(length(tspan), Nx);
    t_id = tspan;
end

if length(t_id) ~= length(tspan)
    U_id_interp = zeros(length(tspan), Nx);
    for i = 1:Nx
        U_id_interp(:, i) = interp1(t_id, U_id(:, i), tspan, 'linear', 'extrap');
    end
    U_id = U_id_interp;
    t_id = tspan;
end

validForExport = selectedConverged && simulationReachedEnd && ...
    isequal(size(U_exact), size(U_id)) && ...
    all(isfinite(U_exact), 'all') && all(isfinite(U_id), 'all');
validForExport = validForExport && coefficientCheck;
if isequal(size(U_exact), size(U_id))
    U_plot = U_id;
    t_plot = t_id;
else
    U_plot = zeros(size(U_exact));
    t_plot = tspan;
end
U_plot(~isfinite(U_plot)) = 0;
U_exact_plot = U_exact;
U_exact_plot(~isfinite(U_exact_plot)) = 0;

% Quantitative diagnostics used by the figure, manuscript, and source data.
residual = b - A * Xi_final;
weakResidualRelativeL2 = norm(residual) / norm(b);
coefficientRelativeL2 = norm(Xi_final - coefficientTruth) / ...
    norm(coefficientTruth);
fieldRelativeFro = norm(U_exact_plot - U_plot, 'fro') / ...
    norm(U_exact_plot, 'fro');
rel_err_t = sqrt(sum((U_exact_plot - U_plot).^2, 2)) ./ ...
    sqrt(sum(U_exact_plot.^2, 2));
index10 = find(rel_err_t > 0.10, 1, 'first');
index50 = find(rel_err_t > 0.50, 1, 'first');
if isempty(index10), predictionHorizon10 = t(end); else, predictionHorizon10 = t(index10); end
if isempty(index50), predictionHorizon50 = t(end); else, predictionHorizon50 = t(index50); end

E_exact = mean(abs(fft(U_exact_plot.')).^2, 2).';
E_id = mean(abs(fft(U_plot.')).^2, 2).';
k_plot = fftshift([0:Nx/2-1 -Nx/2:-1]');
E_exact = fftshift(E_exact);
E_id = fftshift(E_id);
spectrumRelativeL2 = norm(E_exact - E_id) / norm(E_exact);
spectrumFloor = 1e-12 * max([E_exact, E_id], [], 'all');

commonPdfEdges = linspace(min([U_exact_plot(:); U_plot(:)]), ...
    max([U_exact_plot(:); U_plot(:)]), 51);
[h_ex, ~] = histcounts(U_exact_plot(:), commonPdfEdges, ...
    'Normalization', 'pdf');
[h_id, ~] = histcounts(U_plot(:), commonPdfEdges, ...
    'Normalization', 'pdf');
x_pdf = (commonPdfEdges(1:end-1) + commonPdfEdges(2:end)) / 2;
pdfL1 = sum(abs(h_ex - h_id)) * mean(diff(commonPdfEdges));

metrics = struct( ...
    'NoiseFraction', noise_level, ...
    'SelectedParameter', best_mu, ...
    'SelectedBIC', solverResult.bic(solverResult.selected_index), ...
    'SelectedIterations', selectedIterations, ...
    'SelectedConverged', selectedConverged, ...
    'CoefficientRelativeL2', coefficientRelativeL2, ...
    'WeakResidualRelativeL2', weakResidualRelativeL2, ...
    'FieldRelativeFro', fieldRelativeFro, ...
    'PredictionHorizon10Percent', predictionHorizon10, ...
    'PredictionHorizon50Percent', predictionHorizon50, ...
    'SpectrumRelativeL2', spectrumRelativeL2, ...
    'PdfL1', pdfL1, ...
    'SimulationReachedEnd', simulationReachedEnd, ...
    'CoefficientCheck', coefficientCheck);

fprintf('Coefficient relative L2: %.6g\n', coefficientRelativeL2);
fprintf('Weak residual relative L2: %.6g\n', weakResidualRelativeL2);
fprintf('Field relative Frobenius error: %.6g\n', fieldRelativeFro);
% Historical metric field names are retained for file compatibility; these
% threshold times measure reintegration over the fitting interval.
fprintf('Reintegration error threshold times (10%%, 50%%): %.6g, %.6g\n', ...
    predictionHorizon10, predictionHorizon50);
fprintf('Spectrum relative L2: %.6g\n', spectrumRelativeL2);
fprintf('PDF L1 distance: %.6g\n', pdfL1);

%% 6. Visualization
fieldLimit = max(abs([U_exact_plot(:); U_plot(:)]));
if ~isfinite(fieldLimit) || fieldLimit <= 0
    fieldLimit = 1;
end
fieldLim = [-fieldLimit, fieldLimit];
fieldMap = paperfig.divergingMap(257);
errorMap = paperfig.sequentialMap(256, 'error');
errorVisual = errorMap(round(0.75 * size(errorMap, 1)), :);
truthVisual = paperfig.methodStyle("Ground truth");
identifiedVisual = paperfig.methodStyle("Weak SINDy");
f_ks = paperfig.create('double', 'HeightMm', 125, ...
    'Name', 'KS weak SINDy');
layout = tiledlayout(f_ks, 2, 3, ...
    'TileSpacing', 'compact', 'Padding', 'loose');
axKs = gobjects(1, 6);

% 1. Spatiotemporal state fields
axKs(1) = nexttile(layout);
imagesc(axKs(1), t, x, U_exact_plot.');
title(axKs(1), 'Reference');
xlabel(axKs(1), 'Time');
ylabel(axKs(1), 'Space');
clim(axKs(1), fieldLim);
colormap(axKs(1), fieldMap);

axKs(2) = nexttile(layout);
imagesc(axKs(2), t_plot, x, U_plot.');
title(axKs(2), ['Identified (' num2str(noise_level*100) '% noise)']);
xlabel(axKs(2), 'Time');
ylabel(axKs(2), 'Space');
clim(axKs(2), fieldLim);
colormap(axKs(2), fieldMap);
cbField = colorbar(axKs(2));
cbField.Label.String = 'u';
cbField.Label.FontSize = 8;
set(cbField, 'FontName', 'Arial', 'FontSize', 7);

% 2. Relative error over time
axKs(3) = nexttile(layout);
plot(axKs(3), t, rel_err_t, 'Color', errorVisual, ...
    'LineWidth', identifiedVisual.LineWidth);
hold(axKs(3), 'on');
yline(axKs(3), 0.5, '--', '50% error', 'Color', [0.3 0.3 0.3], ...
    'LineWidth', 1.0, 'FontSize', 7, ...
    'LabelHorizontalAlignment', 'left', ...
    'LabelVerticalAlignment', 'bottom');
title(axKs(3), 'Relative reintegration error');
xlabel(axKs(3), 'Time');
ylabel(axKs(3), 'L_2 relative error');
xlim(axKs(3), [t(1), t(end)]);
ylim(axKs(3), [0, max(0.55, 1.05 * max(rel_err_t))]);

% 3. Coefficient recovery
axKs(4) = nexttile(layout);
termIndex = 1:numel(feature_names);
plot(axKs(4), coefficientTruth, termIndex, 'o', ...
    'Color', truthVisual.Color, 'MarkerFaceColor', 'white', ...
    'MarkerSize', 4.5, 'LineStyle', 'none', ...
    'DisplayName', 'Reference');
hold(axKs(4), 'on');
plot(axKs(4), Xi_final, termIndex, identifiedVisual.Marker, ...
    'Color', identifiedVisual.Color, ...
    'MarkerFaceColor', identifiedVisual.Color, ...
    'MarkerSize', 4.5, 'LineStyle', 'none', ...
    'DisplayName', 'Identified');
xline(axKs(4), 0, ':', 'Color', [0.65 0.65 0.65], 'LineWidth', 0.8, ...
    'HandleVisibility', 'off');
title(axKs(4), 'Recovered PDE coefficients');
xlabel(axKs(4), 'Coefficient');
yticks(axKs(4), termIndex);
yticklabels(axKs(4), feature_names);
set(axKs(4), 'YDir', 'reverse');
xlim(axKs(4), [-1.15, 0.15]);
ylim(axKs(4), [0.5, 8.5]);
legend(axKs(4), 'Location', 'southeast', 'Box', 'off', 'FontSize', 7);

% 4. Energy spectrum
axKs(5) = nexttile(layout);
axSpectrum = axKs(5);
exactMask = isfinite(E_exact) & E_exact > spectrumFloor;
idMask = isfinite(E_id) & E_id > spectrumFloor;
semilogy(axSpectrum, k_plot(exactMask), E_exact(exactMask), ...
    'Color', truthVisual.Color, 'LineStyle', truthVisual.LineStyle, ...
    'LineWidth', truthVisual.LineWidth, 'DisplayName', 'Reference');
hold(axSpectrum, 'on');
semilogy(axSpectrum, k_plot(idMask), E_id(idMask), ...
    'Color', identifiedVisual.Color, ...
    'LineStyle', identifiedVisual.LineStyle, ...
    'LineWidth', identifiedVisual.LineWidth, ...
    'DisplayName', 'Identified');
title(axSpectrum, 'Energy spectrum');
xlabel(axSpectrum, 'Wavenumber, k');
ylabel(axSpectrum, 'Energy');
legend(axSpectrum, 'Location', 'southeast', 'Box', 'off', 'FontSize', 7);
xlim(axSpectrum, [-Nx/4, Nx/4]);

% 5. PDF comparison
axKs(6) = nexttile(layout);
plot(axKs(6), x_pdf, h_ex, ...
    'Color', truthVisual.Color, 'LineStyle', truthVisual.LineStyle, ...
    'LineWidth', truthVisual.LineWidth, 'DisplayName', 'Reference');
hold(axKs(6), 'on');
plot(axKs(6), x_pdf, h_id, ...
    'Color', identifiedVisual.Color, ...
    'LineStyle', identifiedVisual.LineStyle, ...
    'LineWidth', identifiedVisual.LineWidth, ...
    'DisplayName', 'Identified');
title(axKs(6), 'Probability density');
xlabel(axKs(6), 'u');
ylabel(axKs(6), 'Probability density');

paperfig.applyAxes(axKs);
grid(axKs(3:6), 'on');
paperfig.labelPanels(axKs, 'XPosition', -0.08, ...
    'YPositions', [1.08, 1.08, 1.08, 1.08, 1.08, 1.08]);

sourceDataDirectory = fullfile(packageRoot, 'output', 'source_data');
if validForExport && ~exist(sourceDataDirectory, 'dir')
    mkdir(sourceDataDirectory);
end
if validForExport
    sourceDataPath = fullfile(sourceDataDirectory, 'kuramoto_sivashinsky_source_data.mat');
    save(sourceDataPath, 'x', 't', 'U_exact', 'U_noisy', 'U_id', ...
        'feature_names', ...
        'coefficientTruth', 'Xi_final', 'rel_err_t', 'k_plot', ...
        'E_exact', 'E_id', 'x_pdf', 'h_ex', 'h_id', 'mu_seq', ...
        'solverResult', 'metrics');
end

paperfig.export(f_ks, 'FIG12_kuramoto_sivashinsky', 'Kind', 'mixed', ...
    'ValidForExport', validForExport, ...
    'Overwrite', paperfig.generatedOverwrite());

%% Helper Function for Dynamics
function ut = compute_identified_dynamics_ks(u, k, c)
    u_hat = fft(u);

    % Compute terms spectrally
    term_ux = real(ifft(1i * k .* u_hat));
    term_uxx = real(ifft(-k.^2 .* u_hat));
    term_uxxx = real(ifft(-1i * k.^3 .* u_hat));
    term_uxxxx = real(ifft(k.^4 .* u_hat));
    term_u = u;
    term_u2 = u.^2;
    term_uux = u .* term_ux;

    % Combine
    ut = c.ux * term_ux + ...
         c.uxx * term_uxx + ...
         c.uxxx * term_uxxx + ...
         c.uxxxx * term_uxxxx + ...
         c.uux * term_uux + ...
         c.u * term_u + ...
         c.u2 * term_u2;
end
