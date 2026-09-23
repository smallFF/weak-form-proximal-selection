function methods = benchmark_methods()
%BENCHMARK_METHODS Canonical solver list used by all manuscript benchmarks.
%
% STLS is retained as the standard sparse-regression baseline.  The remaining
% methods use PG_Nonconvex_Certified so that their implementation matches the
% penalty definitions and convergence discussion in THEORETICAL_ANALYSIS.md.

methods = struct( ...
    'name',       {'STLS', 'SR3-L0', 'L1', 'L0', 'L1/2', 'Log', 'Rat', 'ArcTan', 'S-ArcTan'}, ...
    'solver',     {'STLS', 'SR3', 'PG', 'PG', 'PG', 'PG', 'PG', 'PG', 'PG'}, ...
    'penalty',    {'', 'L0', 'L1', 'L0', 'L1/2', 'Log', 'Rat', 'ArcTan', 'S-ArcTan'});
end
