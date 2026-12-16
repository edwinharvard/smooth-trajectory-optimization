% Run this script with adaptive_trajectory.m in the same folder/on the path.
% Requires MATLAB Optimization Toolbox (quadprog).
% Each segment lasts one time unit, with local time tau in [0, 1].

waypoints = [0, 0.62, 0.28, 0.88, 0.42, 1.00];
nSegments = numel(waypoints) - 1;
goal = 0.001;
maxIterations = 200;

% Position bounds apply only on the specified local-time intervals.
limits = struct('segment', {}, 'type', {}, 'bound', {}, ...
    'sense', {}, 'interval', {});
limits(1) = struct('segment', 1, 'type', 'position', 'bound', 0.65, 'sense', 'upper', 'interval', [0.20, 0.80]);
limits(2) = struct('segment', 1, 'type', 'position', 'bound', 0.12, 'sense', 'lower', 'interval', [0.20, 0.80]);
limits(3) = struct('segment', 2, 'type', 'position', 'bound', 0.5, 'sense', 'upper', 'interval', [0.20, 0.90]);
limits(4) = struct('segment', 2, 'type', 'position', 'bound', 0.3, 'sense', 'lower', 'interval', [0.20, 0.90]);
limits(5) = struct('segment', 3, 'type', 'position', 'bound', 1, 'sense', 'upper', 'interval', [0.25, 0.75]);
limits(6) = struct('segment', 3, 'type', 'position', 'bound', 0.2, 'sense', 'lower', 'interval', [0.25, 0.75]);
limits(7) = struct('segment', 4, 'type', 'position', 'bound', 0.6, 'sense', 'upper', 'interval', [0.10, 0.85]);
limits(8) = struct('segment', 4, 'type', 'position', 'bound', 0.1, 'sense', 'lower', 'interval', [0.10, 0.85]);
limits(9) = struct('segment', 5, 'type', 'position', 'bound', 1.1, 'sense', 'upper', 'interval', [0.20, 0.90]);
limits(10) = struct('segment', 5, 'type', 'position', 'bound', 0, 'sense', 'lower', 'interval', [0.20, 0.90]);

[x, result] = trajectory(waypoints, limits, goal, maxIterations, 'uniform');

fprintf('%s\n', result.message);
fprintf('Elapsed time: %.3f s; QP solves: %d; sampled inequalities: %d\n', ...
    result.elapsedTime, result.iterations, size(result.A, 1));
fprintf('Maximum continuous violation: %.6g\n', result.maxViolation);

% Plot only a successful trajectory meeting the requested tolerance.
if result.success
    figure;
    hold on;

    for k = 1:nSegments
        cols = 6*(k-1) + (1:6);
        c = x(cols);
        tau = linspace(0, 1, 200);
        tt = (k-1) + tau;
        p = polyval(flipud(c), tau);
        plot(tt, p, 'b', 'LineWidth', 1.5);
    end

    plot(0:nSegments, waypoints, 'ko', 'MarkerFaceColor', 'k');

    for j = 1:numel(limits)
        % This figure shows position, so only draw position bounds.
        if ~strcmp(limits(j).type, 'position')
            continue;
        end
        times = limits(j).interval + (limits(j).segment - 1);
        if strcmp(limits(j).sense, 'upper')
            style = '--r';
        else
            style = '--g';
        end
        plot(times, [limits(j).bound, limits(j).bound], ...
            style, 'LineWidth', 1.5);
    end

    grid on;
    xlabel('Time');
    ylabel('Position');
    title('Adaptive Position Trajectory and Constraints');
end
