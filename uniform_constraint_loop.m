% Replace the adaptive for-loop with this block in your original script.
% Keep the original midpoint initialization, plotting, and helper functions.
% Start each comparison from fresh A, b, and info (not the adaptive result).

nIntervals = 2;            % First refinement: endpoints plus midpoint
maxIntervals = 4096;       % Prevent excessive growth from repeated doubling
duplicateTolerance = 1e-10;

for iteration = 1:maxIterations
    [x, fval, exitflag, output] = ...
        quadprog(H, f, A, b, Aeq, beq);

    if exitflag <= 0
        fprintf('QP solve failed: %s\n', output.message);
        break;
    end

    maxViolation = calculate_feasibility_error(x, limits);
    fprintf('Iteration %d: %d constraints, max violation = %.6g\n', ...
        iteration, size(A, 1), maxViolation);

    if maxViolation <= goal
        break;
    end

    if iteration == maxIterations
        fprintf('Stopped: iteration limit reached without convergence.\n');
        break;
    end

    if nIntervals > maxIntervals
        fprintf('Stopped: uniform grid limit reached without convergence.\n');
        break;
    end

    nAdded = 0;
    for j = 1:numel(limits)
        times = linspace(limits(j).interval(1), ...
                         limits(j).interval(2), nIntervals + 1);

        for tau = times
            % Skip points already enforced for this particular rule.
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
        fprintf('Stopped: refinement added no new constraint points.\n');
        break;
    end

    nIntervals = 2*nIntervals;
end
