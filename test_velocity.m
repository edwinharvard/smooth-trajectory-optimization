waypoints = [0,0; 1,0; 3,0];
nSegments = size(waypoints,1) - 1;

goal = 0.001;
maxIterations = 100;
vmax = 2.5;

limits = struct('segment', {}, 'type', {}, 'bound', {}, ...
    'sense', {}, 'interval', {}, 'axis', {});

for k = 1:nSegments
    limits(end+1) = struct( ...
        'segment', k, 'type', 'velocity', ...
        'bound', vmax, 'sense', 'upper', ...
        'interval', [0,1], 'axis', 'x');

    limits(end+1) = struct( ...
        'segment', k, 'type', 'velocity', ...
        'bound', 0, 'sense', 'lower', ...
        'interval', [0,1], 'axis', 'x');
end

methods = {'adaptive', 'uniform'};
styles = {'b-', 'r--'};
tau = linspace(0,1,1000);

figure;
hold on;
grid on;

for m = 1:2
    timer = tic;
    [coefficients, result] = trajectory2d( ...
        waypoints, limits, goal, maxIterations, methods{m});
    elapsed = toc(timer);

    fprintf(['%s: success = %d, %.6f s, %d solves, ' ...
             '%d inequalities, max violation = %.6g\n'], ...
        methods{m}, result.success, elapsed, result.iterations, ...
        size(result.A,1), result.maxViolation);

    if ~result.success
        fprintf('%s\n', result.message);
        continue;
    end

    for k = 1:nSegments
        cols = 12*(k-1) + (1:6);
        velocity = polyder(flipud(coefficients(cols)).');

        h = plot((k-1)+tau, polyval(velocity,tau), ...
            styles{m}, 'LineWidth', 2);

        if k == 1
            h.DisplayName = methods{m};
        else
            h.HandleVisibility = 'off';
        end
    end
end

yline(vmax, 'k:', 'DisplayName', 'Upper velocity bound');
yline(0, 'k:', 'HandleVisibility', 'off');
xline(1, 'k--', 'HandleVisibility', 'off');

xlabel('Time');
ylabel('X velocity');
title('Velocity-constrained trajectory with unequal waypoint spacing');
legend('Location', 'best');