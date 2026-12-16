function [x, result] = trajectory(waypoints, limits, goal, maxIterations, method)
%TRAJECTORY Minimum-jerk, piecewise-quintic trajectory in 1D.
%   [x, result] = trajectory(waypoints, limits, goal, maxIterations, method)
%   method is 'adaptive' (default) or 'uniform'.
%   Each segment has unit duration and local time tau in [0, 1].
%   x contains six coefficients per segment, ordered from tau^0 to tau^5.
%   Enforces waypoints, continuous velocity/acceleration, and zero starting
%   and finishing velocities. Endpoint accelerations are free.
%   Both methods start with each rule's midpoint. Adaptive adds the worst
%   violation; uniform adds endpoints, then repeatedly halves grid spacing.
%   All previously enforced points are retained.
%   limits fields: segment, type, bound, sense, interval.
%   Supported types: position, velocity, acceleration; senses: upper/lower.
%   Requires MATLAB Optimization Toolbox. No plotting occurs here.
%   Check result.success before using x as a tolerance-feasible trajectory.

    if nargin < 5
        method = 'adaptive';
    end
    method = validatestring(method, {'adaptive', 'uniform'});

    validateattributes(waypoints, {'numeric'}, ...
        {'vector', 'real', 'finite'});
    if numel(waypoints) < 2
        error('At least two waypoints are required.');
    end
    validateattributes(goal, {'numeric'}, {'scalar', 'real', 'finite', 'nonnegative'});
    validateattributes(maxIterations, {'numeric'}, ...
        {'scalar', 'integer', 'positive', 'finite'});
    nSegments = numel(waypoints) - 1;

    for j = 1:numel(limits)
        validateattributes(limits(j).segment, {'numeric'}, ...
            {'scalar', 'integer', '>=', 1, '<=', nSegments});
        validateattributes(limits(j).bound, {'numeric'}, {'scalar', 'real', 'finite'});
        validateattributes(limits(j).interval, {'numeric'}, ...
            {'vector', 'numel', 2, 'real', 'finite', '>=', 0, '<=', 1});
        if limits(j).interval(1) > limits(j).interval(2)
            error('Constraint intervals must be in increasing order.');
        end
    end

    % Hsegment = 2*integral(jerkBasis'*jerkBasis, 0, 1).
    % These are the exact values of the integrals in the original script.
    Hsegment = zeros(6);
    Hsegment(4:6, 4:6) = 2*[36, 72, 120; 72, 192, 360; 120, 360, 720];
    H = kron(eye(nSegments), Hsegment);
    f = zeros(6*nSegments, 1);

    r0 = [1, 0, 0, 0, 0, 0];
    r1 = [1, 1, 1, 1, 1, 1];
    v0 = [0, 1, 0, 0, 0, 0];
    v1 = [0, 1, 2, 3, 4, 5];
    a0 = [0, 0, 2, 0, 0, 0];
    a1 = [0, 0, 2, 6, 12, 20];

    Aeq = zeros(0, 6*nSegments);
    beq = zeros(0, 1);
    for k = 1:nSegments
        Aeq(end+1, :) = placeBasis(r0, k, nSegments);
        beq(end+1, 1) = waypoints(k);
        Aeq(end+1, :) = placeBasis(r1, k, nSegments);
        beq(end+1, 1) = waypoints(k+1);
    end
    for k = 1:nSegments-1
        Aeq(end+1, :) = placeBasis(v1, k, nSegments) - placeBasis(v0, k+1, nSegments);
        beq(end+1, 1) = 0;
        Aeq(end+1, :) = placeBasis(a1, k, nSegments) - placeBasis(a0, k+1, nSegments);
        beq(end+1, 1) = 0;
    end
    Aeq(end+1, :) = placeBasis(v0, 1, nSegments);
    beq(end+1, 1) = 0;
    Aeq(end+1, :) = placeBasis(v1, nSegments, nSegments);
    beq(end+1, 1) = 0;

    info = struct('constraint', {}, 'time', {});
    A = zeros(0, 6*nSegments);
    b = zeros(0, 1);
    for j = 1:numel(limits)
        tau = mean(limits(j).interval);
        [row, rhs] = makeConstraintRow(limits(j), tau, nSegments);
        A(end+1, :) = row;
        b(end+1, 1) = rhs;
        info(end+1) = struct('constraint', j, 'time', tau);
    end

    options = optimoptions('quadprog', 'Display', 'off');
    duplicateTolerance = 1e-10;
    nIntervals = 2;       % First uniform refinement: endpoints plus midpoint
    maxIntervals = 4096;  % Cap on subintervals per rule for uniform refinement
    success = false;
    timer = tic;

    for iteration = 1:maxIterations
        [x, fval, exitflag, output] = ...
            quadprog(H, f, A, b, Aeq, beq, [], [], [], options);
        maxViolation = NaN; % Do not report a previous solution's violation.
        if exitflag <= 0
            message = sprintf('QP solve failed: %s', output.message);
            break;
        end

        [maxViolation, worstIndex, worstTime] = calculate_feasibility_error(x, limits);
        fprintf('Iteration %d: %d constraints, max violation = %.6g\n', ...
            iteration, size(A, 1), maxViolation);
        if maxViolation <= goal
            success = true;
            message = 'Converged to the requested feasibility tolerance.';
            break;
        end

        if iteration == maxIterations
            message = 'Stopped: iteration limit reached without convergence.';
            break;
        end

        switch method
            case 'adaptive'
                [row, rhs] = makeConstraintRow(limits(worstIndex), worstTime, nSegments);
                sameRow = max(abs(A - row), [], 2) <= duplicateTolerance;
                sameBound = abs(b - rhs) <= duplicateTolerance;
                if any(sameRow & sameBound)
                    message = ['Stopped: an existing constraint is still violated. ' ...
                        'Check solver residuals and verification code.'];
                    break;
                end
                A(end+1, :) = row;
                b(end+1, 1) = rhs;
                info(end+1) = struct('constraint', worstIndex, 'time', worstTime);

            case 'uniform'
                if nIntervals > maxIntervals
                    message = 'Stopped: uniform grid limit reached without convergence.';
                    break;
                end

                nAdded = 0;
                for j = 1:numel(limits)
                    times = linspace(limits(j).interval(1), ...
                        limits(j).interval(2), nIntervals + 1);
                    for tau = times
                        alreadyPresent = any([info.constraint] == j & ...
                            abs([info.time] - tau) <= duplicateTolerance);
                        if alreadyPresent
                            continue;
                        end
                        [row, rhs] = makeConstraintRow(limits(j), tau, nSegments);
                        A(end+1, :) = row;
                        b(end+1, 1) = rhs;
                        info(end+1) = struct('constraint', j, 'time', tau);
                        nAdded = nAdded + 1;
                    end
                end
                if nAdded == 0
                    message = 'Stopped: refinement added no new constraint points.';
                    break;
                end
                nIntervals = 2*nIntervals;
        end
    end

    result.method = method;
    result.success = success;
    result.message = message;
    result.elapsedTime = toc(timer); % Solve/refinement loop, excluding setup.
    result.iterations = iteration;
    result.maxViolation = maxViolation;
    result.fval = fval; % Integrated squared jerk, since H includes factor 2.
    result.exitflag = exitflag;
    result.output = output;
    result.A = A;
    result.b = b;
    result.info = info;
end

function [maxViolation, worstIndex, worstTime] = calculate_feasibility_error(x, limits)
    maxViolation = 0;
    worstIndex = [];
    worstTime = [];
    for i = 1:numel(limits)
        cols = 6*(limits(i).segment - 1) + (1:6);
        c = x(cols);
        % Descending-power coefficients for the quantity being constrained.
        switch limits(i).type
            case 'position'
                coeffs = flipud(c).';
            case 'velocity'
                coeffs = [5*c(6), 4*c(5), 3*c(4), 2*c(3), c(2)];
            case 'acceleration'
                coeffs = [20*c(6), 12*c(5), 6*c(4), 2*c(3)];
            otherwise
                error('Unknown constraint type.');
        end
        derivativeCoeffs = polyder(coeffs);
        if all(derivativeCoeffs == 0)
            stationary = [];
        else
            stationary = roots(derivativeCoeffs);
        end
        t0 = limits(i).interval(1);
        t1 = limits(i).interval(2);
        nearReal = abs(imag(stationary)) <= 1e-10*(1 + abs(real(stationary)));
        stationary = real(stationary(nearReal));
        stationary = stationary(stationary > t0 & stationary < t1);
        times = [t0; stationary(:); t1];
        values = polyval(coeffs, times);
        switch limits(i).sense
            case 'upper'
                violations = values - limits(i).bound;
            case 'lower'
                violations = limits(i).bound - values;
            otherwise
                error('Unknown constraint sense.');
        end
        [ruleViolation, idx] = max(violations);
        if ruleViolation > maxViolation
            maxViolation = ruleViolation;
            worstTime = times(idx);
            worstIndex = i;
        end
    end
end

function [row, rhs] = makeConstraintRow(rule, tau, nSegments)
    switch rule.type
        case 'position'
            basis = [1, tau, tau^2, tau^3, tau^4, tau^5];
        case 'velocity'
            basis = [0, 1, 2*tau, 3*tau^2, 4*tau^3, 5*tau^4];
        case 'acceleration'
            basis = [0, 0, 2, 6*tau, 12*tau^2, 20*tau^3];
        otherwise
            error('Unknown constraint type.');
    end
    row = placeBasis(basis, rule.segment, nSegments);
    rhs = rule.bound;
    switch rule.sense
        case 'upper'
            % Already in row*x <= rhs form.
        case 'lower'
            row = -row;
            rhs = -rhs;
        otherwise
            error('Unknown constraint sense.');
    end
end

function row = placeBasis(basis, segmentIndex, nSegments)
    row = zeros(1, 6*nSegments);
    cols = 6*(segmentIndex - 1) + (1:6);
    row(cols) = basis;
end
