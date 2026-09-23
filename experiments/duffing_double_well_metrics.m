function diagnostic = duffing_double_well_metrics( ...
    config, xi, charset, initial_states)
%DUFFING_DOUBLE_WELL_METRICS Potential and paired attraction-basin metrics.

arguments
    config (1,1) struct
    xi (:,2) double
    charset
    initial_states (2,:) double
end

coefficient = displacement_coefficients(xi, charset);
x_grid = config.potential_grid(:);
force_grid = polyval(fliplr(coefficient), x_grid);
potential = -cumtrapz(x_grid, force_grid);
potential = potential - min(potential);
[stable, unstable, barrier] = stationary_points(coefficient, config);

exact_rhs = @(state) [state(2, :); ...
    (-config.damping * state(2, :) ...
    -config.linear_stiffness * state(1, :) ...
    -config.cubic_stiffness * state(1, :).^3)];
identified_rhs = @(state) (getLibrary(state.', ...
    config.polynomial_degree) * xi).';
exact_well = terminal_wells(exact_rhs, initial_states, config);
identified_well = terminal_wells(identified_rhs, initial_states, config);
paired = exact_well ~= 0 & identified_well ~= 0;
if any(paired)
    basin_agreement = mean(exact_well(paired) == identified_well(paired));
else
    basin_agreement = NaN;
end

diagnostic = struct();
diagnostic.potential_x = x_grid;
diagnostic.potential = potential;
diagnostic.force_coefficients = coefficient;
diagnostic.stable_equilibria = stable;
diagnostic.unstable_equilibrium = unstable;
diagnostic.barrier_height = barrier;
diagnostic.exact_terminal_well = exact_well;
diagnostic.identified_terminal_well = identified_well;
diagnostic.basin_agreement = basin_agreement;
diagnostic.right_fraction_exact = right_fraction(exact_well);
diagnostic.right_fraction_identified = right_fraction(identified_well);
diagnostic.classified_fraction_exact = mean(exact_well ~= 0);
diagnostic.classified_fraction_identified = mean(identified_well ~= 0);
diagnostic.topology_valid = true;
end

function coefficient = displacement_coefficients(xi, charset)
names = string(charset);
terms = ["1", "x1", "x1x1", "x1x1x1"];
coefficient = zeros(1, numel(terms));
for power = 1:numel(terms)
    match = find(names == terms(power), 1);
    if ~isempty(match)
        coefficient(power) = xi(match, 2);
    end
end
end

function [stable, unstable, barrier] = stationary_points(coefficient, config)
descending = fliplr(coefficient);
first_nonzero = find(abs(descending) > 1e-12, 1);
if isempty(first_nonzero)
    error('duffing_double_well_metrics:InvalidTopology', ...
        'The identified displacement force is identically zero.');
end
root_values = roots(descending(first_nonzero:end));
root_values = sort(real(root_values(abs(imag(root_values)) <= 1e-8)));
domain = [min(config.potential_grid), max(config.potential_grid)];
root_values = root_values( ...
    root_values >= domain(1) & root_values <= domain(2));
derivative = coefficient(2) ...
    + 2 * coefficient(3) * root_values ...
    + 3 * coefficient(4) * root_values.^2;
stable = root_values(derivative < -1e-8).';
unstable_values = root_values(derivative > 1e-8).';
if numel(stable) ~= 2 || numel(unstable_values) ~= 1
    error('duffing_double_well_metrics:InvalidTopology', ...
        'Expected two stable wells and one unstable equilibrium.');
end
stable = sort(stable);
unstable = unstable_values(1);
potential_at = @(x) -(coefficient(1) * x ...
    + coefficient(2) * x.^2 / 2 ...
    + coefficient(3) * x.^3 / 3 ...
    + coefficient(4) * x.^4 / 4);
barrier = potential_at(unstable) - mean(potential_at(stable));
if ~isfinite(barrier) || barrier <= 0
    error('duffing_double_well_metrics:InvalidBarrier', ...
        'The identified barrier height must be finite and positive.');
end
end

function wells = terminal_wells(rhs, initial_states, config)
n_states = size(initial_states, 2);
wells = zeros(1, n_states);
state = initial_states;
n_steps = ceil(config.basin_horizon / config.basin_time_step);
step = config.basin_horizon / n_steps;
for step_index = 1:n_steps
    k1 = rhs(state);
    k2 = rhs(state + 0.5 * step * k1);
    k3 = rhs(state + 0.5 * step * k2);
    k4 = rhs(state + step * k3);
    state = state + (step / 6) * (k1 + 2*k2 + 2*k3 + k4);
end
final_x = state(1, :);
finite = isfinite(final_x);
wells(finite & final_x > config.terminal_tolerance) = 1;
wells(finite & final_x < -config.terminal_tolerance) = -1;
end

function fraction = right_fraction(wells)
classified = wells ~= 0;
if any(classified)
    fraction = mean(wells(classified) == 1);
else
    fraction = NaN;
end
end
