classdef SparseIdentification_IntegralForm < handle
    %SPARSEIDENTIFICATION_INTEGRALFORM Build weak-form regression systems.

    properties
        T
        S
        A
        b
        Charset
        structures_and_coefficients
    end

    methods
        function obj = SparseIdentification_IntegralForm(time, states)
            if size(states, 1) ~= numel(time)
                error('SparseIdentification_IntegralForm:SizeMismatch', ...
                    'The time vector and state matrix must have equal row counts.');
            end
            if numel(time) < 2 || any(~isfinite(time), 'all') || ...
                    any(~isfinite(states), 'all')
                error('SparseIdentification_IntegralForm:InvalidData', ...
                    'Time and state data must be finite and contain at least two samples.');
            end
            obj.T = time(:);
            obj.S = states;
        end

        function obj = getLibrary_WeakFormConv(obj, maxPolynomialDegree, options)
            %GETLIBRARY_WEAKFORMCONV Construct Galerkin weak-form moments.
            %
            % For x' = Theta(x) Xi and a compactly supported test function
            % phi, integration by parts gives
            %   - integral x(t) phi'(t) dt = integral Theta(x(t)) phi(t) dt Xi.

            if nargin < 3 || isempty(options)
                options = struct();
            end
            options = applyDefaults(options);
            [instantaneousLibrary, charset] = getLibrary( ...
                obj.S, maxPolynomialDegree);
            [isUniform, step] = ...
                SparseIdentification_IntegralForm.isUniformGrid(obj.T);
            if ~isUniform
                step = mean(diff(obj.T));
            end
            if ~(isfinite(step) && step > 0)
                error('SparseIdentification_IntegralForm:InvalidTimeGrid', ...
                    'Time samples must be strictly increasing.');
            end

            windowLength = 2 * round(options.tau / step) + 1;
            windowLength = max(windowLength, 5);
            halfWindow = (windowLength - 1) / 2;
            statesForMoments = obj.S;
            if options.smoothing_window > 1
                statesForMoments = ...
                    SparseIdentification_IntegralForm.movingAverageColumns( ...
                    obj.S, options.smoothing_window);
            end
            centers = SparseIdentification_IntegralForm.selectCenters( ...
                obj.S, windowLength, options.center_mode, ...
                options.overlap_frac, options.num_centers);
            [phi, phiDerivative] = ...
                SparseIdentification_IntegralForm.testFunctionWeights( ...
                windowLength, options.phi_power);
            phi = step * phi;
            phiDerivative = step / max(options.tau, step) * phiDerivative;

            nCenters = numel(centers);
            nFeatures = size(instantaneousLibrary, 2);
            nStates = size(obj.S, 2);
            design = zeros(nCenters, nFeatures);
            response = zeros(nCenters, nStates);
            for centerIndex = 1:nCenters
                center = centers(centerIndex);
                rows = center-halfWindow:center+halfWindow;
                design(centerIndex, :) = ...
                    instantaneousLibrary(rows, :)' * phi;
                response(centerIndex, :) = ...
                    -(statesForMoments(rows, :)' * phiDerivative);
            end

            columnNorms = vecnorm(design);
            columnNorms(columnNorms == 0) = 1;
            obj.A = design;
            obj.b = response;
            obj.Charset = charset;
            obj.structures_and_coefficients = struct('norm_A', columnNorms);
        end
    end

    methods (Static)
        function smoothed = movingAverageColumns(values, windowLength)
            if nargin < 2 || windowLength <= 1
                smoothed = values;
                return
            end
            if mod(windowLength, 2) == 0
                windowLength = windowLength + 1;
            end
            kernel = ones(windowLength, 1) / windowLength;
            smoothed = zeros(size(values));
            for column = 1:size(values, 2)
                smoothed(:, column) = conv(values(:, column), kernel, 'same');
            end
        end

        function [phi, phiDerivative] = testFunctionWeights(windowLength, power)
            if mod(windowLength, 2) == 0
                windowLength = windowLength + 1;
            end
            normalizedTime = linspace(-1, 1, windowLength)';
            phi = (1-normalizedTime.^2).^power;
            phiDerivative = -2*power*normalizedTime .* ...
                (1-normalizedTime.^2).^(power-1);
        end

        function centers = selectCenters(states, windowLength, mode, ...
                overlapFraction, requestedCount)
            nSamples = size(states, 1);
            halfWindow = (windowLength-1)/2;
            firstCenter = halfWindow+1;
            lastCenter = nSamples-halfWindow;
            if lastCenter < firstCenter
                error('SparseIdentification_IntegralForm:WindowTooLong', ...
                    'The weak-form window exceeds the available time series.');
            end
            if nargin < 3 || isempty(mode)
                mode = 'uniform';
            end
            if nargin < 4 || isempty(overlapFraction)
                overlapFraction = 0.5;
            end
            if nargin < 5
                requestedCount = [];
            end
            separation = max(1, round(windowLength * ...
                (1-min(max(overlapFraction, 0), 1))));
            switch lower(mode)
                case 'uniform'
                    if ~isempty(requestedCount) && requestedCount > 0
                        centers = unique(round(linspace( ...
                            firstCenter, lastCenter, requestedCount)));
                    else
                        centers = firstCenter:separation:lastCenter;
                    end
                case 'adaptive'
                    score = sum(abs([zeros(1, size(states, 2)); ...
                        diff(states)]), 2);
                    score = ...
                        SparseIdentification_IntegralForm.movingAverageColumns( ...
                        score, 5);
                    centers = ...
                        SparseIdentification_IntegralForm.pickSeparatedCenters( ...
                        score, firstCenter, lastCenter, separation, ...
                        requestedCount);
                otherwise
                    error('SparseIdentification_IntegralForm:UnknownCenterMode', ...
                        'center_mode must be uniform or adaptive.');
            end
            centers = centers(:)';
        end

        function indices = pickSeparatedCenters(score, firstIndex, ...
                lastIndex, minimumSeparation, requestedCount)
            eligible = false(size(score));
            eligible(firstIndex:lastIndex) = true;
            candidates = score(:);
            candidates(~eligible) = -inf;
            indices = [];
            while true
                [maximum, index] = max(candidates);
                if ~isfinite(maximum)
                    break
                end
                indices(end+1) = index; %#ok<AGROW>
                if ~isempty(requestedCount) && ...
                        numel(indices) >= requestedCount
                    break
                end
                lower = max(index-minimumSeparation, firstIndex);
                upper = min(index+minimumSeparation, lastIndex);
                candidates(lower:upper) = -inf;
            end
            indices = sort(indices);
        end

        function [isUniform, step] = isUniformGrid(time)
            increments = diff(time(:));
            step = increments(1);
            tolerance = max(1e-12, 100*eps(max(abs(time))+1));
            isUniform = all(abs(increments-step) <= tolerance);
        end
    end
end

function options = applyDefaults(options)
defaults = struct('phi_power', 4, 'tau', 0.05, ...
    'smoothing_window', 0, 'center_mode', 'uniform', ...
    'overlap_frac', 0.8, 'num_centers', []);
names = fieldnames(defaults);
for index = 1:numel(names)
    name = names{index};
    if ~isfield(options, name)
        options.(name) = defaults.(name);
    end
end
end
