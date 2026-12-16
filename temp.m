function [x, result] = temp(waypoints, limits, goal, maxIterations, method, algorithm)
%TRAJECTORY2D Minimum-jerk, piecewise-quintic trajectory in 2D.
%   [x, result] = trajectory2d(waypoints, limits, goal, maxIterations, method, algorithm)
%   method is 'adaptive' (default) or 'uniform'.
%   algorithm is the quadprog algorithm: 'active-set' (default) or
%   'interior-point-convex'.
%   Each segment has unit duration and local time tau in [0, 1].
%   x contains twelve coefficients per segment, ordered from tau^0 to tau^5.
%   Enforces waypoints, continuous velocity/acceleration, and zero starting
%   and finishing velocities. Endpoint accelerations are free.
%   Both methods start with each rule's midpoint. Adaptive adds the worst
%   violation; uniform adds endpoints, then repeatedly halves grid spacing.
%   All previously enforced points are retained.
%   With 'active-set', the first QP starts from the straight-line
%   rest-to-rest trajectory (which satisfies every equality constraint) and
%   each later QP is warm-started from the previous solution.
%   limits fields: segment, type, bound, sense, interval, axis.
%   Supported types: position, velocity, acceleration; senses: upper/lower.
%   Requires MATLAB Optimization Toolbox (R2018b+ for 'active-set').
%   No plotting occurs here.
%   Check result.success before using x as a tolerance-feasible trajectory.

    if nargin < 5 || isempty(method)
        method = 'adaptive';
    end
    method = validatestring(method, {'adaptive', 'uniform'});
    if nargin < 6 || isempty(algorithm)
        algorithm = 'active-set';
    end
    algorithm = validatestring(algorithm, {'active-set', 'interior-point-convex'});

    validateattributes(waypoints, {'numeric'}, ...
    {'2d', 'ncols', 2, 'nonempty', 'real', 'finite'});
    if size(waypoints, 1) < 2
        error('At least two waypoints are required.');
    end
    validateattributes(goal, {'numeric'}, {'scalar', 'real', 'finite', 'nonnegative'});
    validateattributes(maxIterations, {'numeric'}, ...
        {'scalar', 'integer', 'positive', 'finite'});
    nSegments = size(waypoints,1) - 1;

    for j = 1:numel(limits)
        validateattributes(limits(j).segment, {'numeric'}, ...
            {'scalar', 'integer', '>=', 1, '<=', nSegments});
        validateattributes(limits(j).bound, {'numeric'}, {'scalar', 'real', 'finite'});
        validateattributes(limits(j).interval, {'numeric'}, ...
            {'vector', 'numel', 2, 'real', 'finite', '>=', 0, '<=', 1});
        if limits(j).interval(1) > limits(j).interval(2)
            error('Constraint intervals must be in increasing order.');
        end
        limits(j).axis = validatestring(limits(j).axis, {'x', 'y'});
    end

    % Hsegment = 2*integral(jerkBasis'*jerkBasis, 0, 1).
    % These are the exact values of the integrals in the original script.
    Hsegment = zeros(6);
    Hsegment(4:6, 4:6) = 2*[36, 72, 120; 72, 192, 360; 120, 360, 720];
    H = kron(eye(2*nSegments), Hsegment);
    f = zeros(6*2*nSegments, 1);

    r0 = [1, 0, 0, 0, 0, 0];
    r1 = [1, 1, 1, 1, 1, 1];
    v0 = [0, 1, 0, 0, 0, 0];
    v1 = [0, 1, 2, 3, 4, 5];
    a0 = [0, 0, 2, 0, 0, 0];
    a1 = [0, 0, 2, 6, 12, 20];

    Aeq = zeros(0, 12*nSegments);
    beq = zeros(0, 1);
    axisNames = 'xy';   % renamed from 'axes'/'axis' to avoid shadowing built-ins

    for d = 1:2
        ax = axisNames(d);

        % Waypoint positions.
        for k = 1:nSegments
            Aeq(end+1,:) = placeBasis(r0, k, nSegments, ax);
            beq(end+1,1) = waypoints(k,d);

            Aeq(end+1,:) = placeBasis(r1, k, nSegments, ax);
            beq(end+1,1) = waypoints(k+1,d);
        end

        % Velocity and acceleration continuity.
        for k = 1:nSegments-1
            Aeq(end+1,:) = placeBasis(v1, k, nSegments, ax) ...
                - placeBasis(v0, k+1, nSegments, ax);
            beq(end+1,1) = 0;

            Aeq(end+1,:) = placeBasis(a1, k, nSegments, ax) ...
                - placeBasis(a0, k+1, nSegments, ax);
            beq(end+1,1) = 0;
        end

        % Zero initial and final velocity.
        Aeq(end+1,:) = placeBasis(v0, 1, nSegments, ax);
        beq(end+1,1) = 0;

        Aeq(end+1,:) = placeBasis(v1, nSegments, nSegments, ax);
        beq(end+1,1) = 0;
    end

    info = struct('constraint', {}, 'time', {});
    A = zeros(0, 6*2*nSegments);
    b = zeros(0, 1);
    for j = 1:numel(limits)
        tau = mean(limits(j).interval);
        [row, rhs] = makeConstraintRow(limits(j), tau, nSegments);
        A(end+1, :) = row;
        b(end+1, 1) = rhs;
        info(end+1) = struct('constraint', j, 'time', tau);
    end

    options = optimoptions('quadprog', 'Algorithm', algorithm, ...
        'Display', 'off', 'MaxIterations', 2000);
    duplicateTolerance = 1e-10;
    nIntervals = 2;       % First uniform refinement: endpoints plus midpoint
    maxIntervals = 4096;  % Cap on subintervals per rule for uniform refinement
    success = false;

    % Starting point for the first QP: straight-line rest-to-rest quintic.
    % It satisfies every equality constraint exactly; quadprog's active-set
    % algorithm handles any inequality rows it violates.
    x = straightLineStart(waypoints);

    timer = tic;

    for iteration = 1:maxIterations
        if strcmp(algorithm, 'active-set')
            x0 = x;     % first pass: straight line; afterwards: previous solution
        else
            x0 = [];    % interior-point-convex ignores x0 (and warns if given)
        end

        [xNew, fval, exitflag, output] = ...
            quadprog(H, f, A, b, Aeq, beq, [], [], x0, options);
        maxViolation = NaN; % Do not report a previous solution's violation.
        if exitflag <= 0
            message = sprintf('QP solve failed (exitflag %d): %s', ...
                exitflag, output.message);
            break;      % x keeps the last successful solution
        end
        x = xNew;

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
                        rule = limits(j);
                        % Initial and final velocities are already fixed to zero.
                        fixedZeroVelocity = strcmp(rule.type, 'velocity') && ...
                            ((rule.segment == 1 && abs(tau) <= duplicateTolerance) || ...
                            (rule.segment == nSegments && abs(tau-1) <= duplicateTolerance));

                        % Skip only bounds that the zero-velocity equality guarantees.
                        impliedByEquality = ...
                            (strcmp(rule.sense, 'upper') && rule.bound >= 0) || ...
                            (strcmp(rule.sense, 'lower') && rule.bound <= 0);

                        if fixedZeroVelocity && impliedByEquality
                            continue;
                        end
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
    result.algorithm = algorithm;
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
    result.Aeq = Aeq;
    result.beq = beq;
    result.H = H;
    result.info = info;
end

function x = straightLineStart(waypoints)
% Rest-to-rest quintic along each straight segment:
%   p(t) = p0 + (p1 - p0)*(10t^3 - 15t^4 + 6t^5),
% i.e. monomial coefficients [p0, 0, 0, 10*D, -15*D, 6*D] with D = p1 - p0.
% Velocity and acceleration are zero at every waypoint, so all waypoint,
% continuity, and endpoint-velocity equality constraints hold exactly.
    nSegments = size(waypoints, 1) - 1;
    shape = [0; 0; 0; 10; -15; 6];
    x = zeros(12*nSegments, 1);
    for k = 1:nSegments
        for d = 1:2      % d = 1: x-coefficients, d = 2: y-coefficients
            cols = 12*(k-1) + 6*(d-1) + (1:6);
            x(cols) = [waypoints(k,d); 0; 0; 0; 0; 0] + ...
                (waypoints(k+1,d) - waypoints(k,d))*shape;
        end
    end
end

function [maxViolation, worstIndex, worstTime] = calculate_feasibility_error(x, limits)
    maxViolation = 0;
    worstIndex = [];
    worstTime = [];
    for i = 1:numel(limits)
        cols = 6*2*(limits(i).segment - 1) + (1:6);
        switch limits(i).axis
            case 'x'
            % First six coefficients of this segment.
            case 'y'
                cols = cols + 6;
            otherwise
                error('Constraint axis must be x or y.');
        end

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

    row = placeBasis(basis, rule.segment, nSegments, rule.axis);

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

function row = placeBasis(basis, segmentIndex, nSegments, axisName)
    row = zeros(1, 12*nSegments);
    cols = 12*(segmentIndex - 1) + (1:6);

    switch axisName
        case 'x'
        case 'y'
            cols = cols + 6;
        otherwise
            error('Axis must be x or y.');
    end

    row(cols) = basis;
end