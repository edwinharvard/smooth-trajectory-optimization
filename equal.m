% define the waypoints and relevant path information
nSegments = 1;
goal = 1;


% define continuous constraints
% Constraint 1: acceleration <= 3 throughout segment 1
limits(1) = struct( ...
    'segment', 1, ...
    'type', 'acceleration', ...
    'bound', 5, ...
    'sense', 'upper', ...
    'interval', [0, 1]);

% Constraint 2: acceleration >= -3 throughout segment 1
limits(2) = struct( ...
    'segment', 1, ...
    'type', 'acceleration', ...
    'bound', -5, ...
    'sense', 'lower', ...
    'interval', [0, 1]);

% Constraint 3: acceleration >= -3 throughout segment 1
limits(3) = struct( ...
    'segment', 1, ...
    'type', 'acceleration', ...
    'bound', 3, ...
    'sense', 'upper', ...
    'interval', [.1, .2]);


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

f = zeros(6,1);

Aeq = [1,1,1,1,1,1; 1,0,0,0,0,0; 0,1,0,0,0,0; 0,1,2,3,4,5; 1, 0.5, 0.25, 0.125, 0.0625, 0.03125];
beq = [1; 0; 0; 0; 2/5]

flag = true;

while flag
    x = quadprog(H,f,A,b,Aeq,beq);
    [maxViolation, worstRule, worstTime] = calculate_feasibility_error(x, limits)
    if maxViolation <= goal
        flag = false;
    elseif maxViolation > goal
        [row, rhs] = makeConstraintRow(worstRule, worstTime, nSegments);
        A = [A; row];
        b = [b; rhs];
    end
    fprintf('+')
end 



% HELPER FUNCTIONS
function [maxViolation, worstRule, worstTime] = calculate_feasibility_error(x, limits)
    maxViolation = 0;
    worstRule = [];
    worstTime = [];
   
    for i = 1:numel(limits)
        cols = 6*(limits(i).segment - 1) + (1:6);
        c = x(cols);
        % focus on acceleration limits first
        a = @(t) 2*c(3) + 6*c(4)*t + 12*c(5)*t.^2 + 20*c(6)*t.^3;

        jerkCoeffs = [60*c(6), 24*c(5), 6*c(4)];

        if all(jerkCoeffs == 0)
            stationary = [];  % Acceleration is constant
        else
            stationary = roots(jerkCoeffs);
        end

        t0 = limits(i).interval(1);
        t1 = limits(i).interval(2);

        % Treat tiny imaginary parts as numerical roundoff
        nearReal = abs(imag(stationary)) <= ...
            1e-10*(1 + abs(real(stationary)));
        stationary = real(stationary(nearReal));

        stationary = stationary(stationary > t0 & stationary < t1);

        times = [t0; stationary(:); t1];
        values = a(times);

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