% define the waypoints and relevant path information
waypoints = [0, 0.62, 0.28, 0.88, 0.42, 1.00];
nSegments = numel(waypoints) - 1;
goal = 0.001;
maxIterations = 200;

% tight position corridors on each segment
limits = struct('segment', {}, 'type', {}, 'bound', {}, 'sense', {}, 'interval', {});

limits(1) = struct('segment', 1, 'type', 'position', 'bound', 0.65, 'sense', 'upper', 'interval', [0.20, 0.80]);
limits(2) = struct('segment', 1, 'type', 'position', 'bound', 0.12, 'sense', 'lower', 'interval', [0.20, 0.80]);

limits(3) = struct('segment', 2, 'type', 'position', 'bound', 0.5, 'sense', 'upper', 'interval', [0.20, 0.90]);
limits(4) = struct('segment', 2, 'type', 'position', 'bound', 0.3, 'sense', 'lower', 'interval', [0.20, 0.90]);

limits(5) = struct('segment', 3, 'type', 'position', 'bound', 1, 'sense', 'upper', 'interval', [0.25, 0.75]);
limits(6) = struct('segment', 3, 'type', 'position', 'bound', 0.2, 'sense', 'lower', 'interval', [0.25, 0.75]);

limits(7) = struct('segment', 4, 'type', 'position', 'bound', 0.6, 'sense', 'upper', 'interval', [0.10, 0.85]);
limits(8) = struct('segment', 4, 'type', 'position', 'bound', 0.1, 'sense', 'lower', 'interval', [0.10, 0.85]);

limits(9)  = struct('segment', 5, 'type', 'position', 'bound', 1.1, 'sense', 'upper', 'interval', [0.20, 0.90]);
limits(10) = struct('segment', 5, 'type', 'position', 'bound', 0, 'sense', 'lower', 'interval', [0.20, 0.90]);

% sampled constraints
info = struct( ...
    'constraint', {}, ...
    'time', {});

% inequality constraints
A = zeros(0, 6*nSegments);
b = zeros(0, 1);

for j = 1:numel(limits)
    tau = mean(limits(j).interval);

    [row, rhs] = makeConstraintRow(limits(j), tau, nSegments);

    A(end+1,:) = row;
    b(end+1,1) = rhs;
    info(end+1) = struct('constraint', j, 'time', tau);
end

t = @(t) t;
H = zeros(6);

H(4,4) = 2 * (6^2) * (1 - 0);
H(4,5) = 2*integral(@(t) 6*24*t, 0, 1);
H(4,6) = 2*integral(@(t) 6*60*t.^2, 0, 1);

H(5,4) = H(4,5);
H(5,5) = 2*integral(@(t) (24*t).^2, 0, 1);
H(5,6) = 2*integral(@(t) (24*t).*(60*t.^2), 0, 1);

H(6,4) = H(4,6);
H(6,5) = H(5,6);
H(6,6) = 2*integral(@(t) (60*t.^2).^2, 0, 1);

Hsegment = H;
H = kron(eye(nSegments), Hsegment);

f = zeros(6*nSegments, 1);

% Basis rows evaluated at local times 0 and 1.
r0 = [1, 0, 0, 0, 0, 0];
r1 = [1, 1, 1, 1, 1, 1];

v0 = [0, 1, 0, 0, 0, 0];
v1 = [0, 1, 2, 3, 4, 5];

a0 = [0, 0, 2, 0, 0, 0];
a1 = [0, 0, 2, 6, 12, 20];

Aeq = zeros(0, 6*nSegments);
beq = zeros(0, 1);

for k = 1:nSegments
    Aeq(end+1,:) = placeBasis(r0, k, nSegments);
    beq(end+1,1) = waypoints(k);

    Aeq(end+1,:) = placeBasis(r1, k, nSegments);
    beq(end+1,1) = waypoints(k+1);
end

for k = 1:nSegments-1
    Aeq(end+1,:) = placeBasis(v1, k, nSegments) - placeBasis(v0, k+1, nSegments);
    beq(end+1,1) = 0;

    Aeq(end+1,:) = placeBasis(a1, k, nSegments) - placeBasis(a0, k+1, nSegments);
    beq(end+1,1) = 0;
end

Aeq(end+1,:) = placeBasis(v0, 1, nSegments);
beq(end+1,1) = 0;

Aeq(end+1,:) = placeBasis(v1, nSegments, nSegments);
beq(end+1,1) = 0;


tic;
for iteration = 1:maxIterations
    [x, fval, exitflag, output] = ...
        quadprog(H,f,A,b,Aeq,beq);

    if exitflag <= 0
        fprintf('QP solve failed: %s\n', output.message);
        break;
    end
    [maxViolation, worstRule, worstTime] = calculate_feasibility_error(x, limits)
    if maxViolation <= goal
        break
    end
    
    [row, rhs] = makeConstraintRow(worstRule, worstTime, nSegments);

    % Check whether this inequality is already present.
    duplicateTolerance = 1e-10;
    sameRow = max(abs(A - row), [], 2) <= duplicateTolerance;
    sameBound = abs(b - rhs) <= duplicateTolerance;

    if any(sameRow & sameBound)
        fprintf(['Stopped: an existing constraint is still violated. ' ...
            'Check solver residuals and verification code.\n']);
        break;
    end

    if iteration == maxIterations
        fprintf('Stopped: iteration limit reached without convergence.\n');
        break;
    end

    A = [A; row];
    b = [b; rhs];
   
    fprintf('+')
end 

toc;

% Plot only if the final solve succeeded and met the tolerance.
if exitflag > 0 && maxViolation <= goal
    figure;
    hold on

    for k = 1:nSegments
        cols = 6*(k-1) + (1:6);
        c = x(cols);

        tau = linspace(0, 1, 200);      % Local segment time
        tt = (k-1) + tau;               % Overall trajectory time

        p = c(1) + c(2)*tau + c(3)*tau.^2 ...
            + c(4)*tau.^3 + c(5)*tau.^4 + c(6)*tau.^5;

        plot(tt, p, 'LineWidth', 1.5)
    end

    plot(0:nSegments, waypoints, 'ko', 'MarkerFaceColor', 'k')

    for j = 1:numel(limits)
        t0 = limits(j).interval(1) + (limits(j).segment - 1);
        t1 = limits(j).interval(2) + (limits(j).segment - 1);

        if strcmp(limits(j).sense, 'upper')
            y = limits(j).bound;
            style = '--r';
        else
            y = limits(j).bound;
            style = '--g';
        end

        plot([t0 t1], [y y], style, 'LineWidth', 1.5)
    end

    grid on
    xlabel('Time')
    ylabel('Position')
    title('Position Trajectory and Constraints')
end


function [maxViolation, worstRule, worstTime] = calculate_feasibility_error(x, limits)
    maxViolation = 0;
    worstRule = [];
    worstTime = [];

    for i = 1:numel(limits)
        cols = 6 * (limits(i).segment - 1) + (1:6);
        c = x(cols);
    
        % Position polynomial on the local segment.
        p = @(t) c(1) + c(2)*t + c(3)*t.^2 + c(4)*t.^3 + c(5)*t.^4 + c(6)*t.^5;
    
        % Use velocity roots to locate interior extrema of position.
        velCoeffs = [5*c(6), 4*c(5), 3*c(4), 2*c(3), c(2)];
    
        if all(velCoeffs == 0)
            stationary = [];
        else
            stationary = roots(velCoeffs);
        end
    
        t0 = limits(i).interval(1);
        t1 = limits(i).interval(2);
    
        % Treat tiny imaginary parts as numerical roundoff.
        nearReal = abs(imag(stationary)) <= ...
            1e-10 * (1 + abs(real(stationary)));
        stationary = real(stationary(nearReal));
    
        stationary = stationary(stationary > t0 & stationary < t1);
    
        times = [t0; stationary(:); t1];
        values = p(times);
    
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
            worstRule = limits(i);
        end
    end
end


function [row, rhs] = makeConstraintRow(rule, tau, nSegments)
% tau is local time within the segment.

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
    
    % Insert the basis into this segment's coefficient columns.
    row = zeros(1, 6*nSegments);
    cols = 6*(rule.segment - 1) + (1:6);
    row(cols) = basis;
    
    rhs = rule.bound;
    
    switch rule.sense
        case 'upper'
            % Already in the form row*c <= rhs.
        case 'lower'
            row = -row;
            rhs = -rhs;
        otherwise
            error('Unknown constraint sense.');
    end
end


% for generating the equality constraint matrices
function row = placeBasis(basis, segmentIndex, nSegments)
    row = zeros(1, 6*nSegments);
    cols = 6*(segmentIndex - 1) + (1:6);
    row(cols) = basis;
end