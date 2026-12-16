% Run this script with adaptive_trajectory.m in the same folder/on the path.
% Requires MATLAB Optimization Toolbox (quadprog).
% Each segment lasts one time unit, with local time tau in [0, 1].

goal = 0.001;
maxIterations = 200;

waypoints = [
    0, 0;
    2, 0;
    2, 1;
    0, 1;
    0, 2;
    2, 2
];

nSegments = size(waypoints,1) - 1;

w = 0.3;  % Corridor half-width

% Each row: [xmin, xmax, ymin, ymax]
corridors = [
    -w,    2+w,  -w,    w;       % Right along y = 0
    2-w,   2+w,  -w,    1+w;     % Up along x = 2
    -w,    2+w,  1-w,   1+w;     % Left along y = 1
    -w,    w,    1-w,   2+w;     % Up along x = 0
    -w,    2+w,  2-w,   2+w      % Right along y = 2
];

assert(size(corridors,1) == nSegments, ...
    'Provide one corridor per segment.');

limits = struct('segment', {}, 'type', {}, 'bound', {}, ...
    'sense', {}, 'interval', {}, 'axis', {});

axes = 'xxyy';
senses = {'lower', 'upper', 'lower', 'upper'};

for k = 1:nSegments
    for side = 1:4
        limits(end+1) = struct( ...
            'segment', k, ...
            'type', 'position', ...
            'bound', corridors(k,side), ...
            'sense', senses{side}, ...
            'interval', [0,1], ...
            'axis', axes(side));
    end
end

[x, result] = temp(waypoints, limits, goal, maxIterations, 'adaptive');
%% ---- Report the constrained solve ----------------------------------------
fprintf('%s\n', result.message);
fprintf('Elapsed time: %.3f s | QP solves: %d | sampled inequalities: %d\n', ...
    result.elapsedTime, result.iterations, size(result.A, 1));
fprintf('Maximum continuous violation: %.3e\n', result.maxViolation);

%% ---- Minimum-jerk solution with equality constraints only ---------------
fprintf('\n--- Solving without inequality constraints ---\n');
[xFree, freeResult] = temp( ...
    waypoints, limits([]), goal, maxIterations, 'adaptive');
if ~freeResult.success
    error('%s', freeResult.message, freeResult.elapsedTime);
else
    fprintf('Elapsed time: %.3f s \n', ...
        freeResult.elapsedTime);
end

%% ---- Side-by-side figure sized for a 6.5 in text width ------------------
fig = makePaperFigure(6.5, 3.0);
tl  = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) Equality-constrained only: shows where the corridors are violated.
ax1 = nexttile(tl);
[h, ext1] = plotCorridorTrajectory(ax1, xFree, waypoints, corridors);
title(ax1, sprintf('(a) Equality constraints only, $J = %.1f$', freeResult.fval));

% (b) Final corridor-constrained trajectory (only if tolerance was met).
ax2 = nexttile(tl);
if result.success
    [~, ext2] = plotCorridorTrajectory(ax2, x, waypoints, corridors);
    title(ax2, sprintf('(b) Corridor constraints, $J = %.1f$', result.fval));
else
    ext2 = ext1;
    text(ax2, 0.5, 0.5, 'Tolerance not met', 'Units', 'normalized', ...
        'HorizontalAlignment', 'center');
    title(ax2, '(b) Corridor constraints');
end

% Same limits on both panels so the trajectories are directly comparable.
ext = [min(ext1(1), ext2(1)), max(ext1(2), ext2(2)), ...
       min(ext1(3), ext2(3)), max(ext1(4), ext2(4))];
pad = 0.1;
for ax = [ax1, ax2]
    axis(ax, 'equal');
    xlim(ax, ext(1:2) + [-pad, pad]);
    ylim(ax, ext(3:4) + [-pad, pad]);
end
ylabel(ax2, '');   % shared y-axis label on the left panel only

% One shared legend below both panels.
lg = legend(ax1, [h.box, h.traj, h.viol, h.wp], ...
    {'Assigned corridor', 'Trajectory', 'Outside corridor', 'Waypoints'}, ...
    'Orientation', 'horizontal');
lg.Layout.Tile = 'south';

% Vector PDF for LaTeX: \includegraphics[width=\textwidth]{corridor_trajectories.pdf}
exportgraphics(fig, 'corridor_trajectories.pdf', 'ContentType', 'vector');


%% ===== Local functions (must stay at the end of the script) ==============

function fig = makePaperFigure(widthIn, heightIn)
% White, print-ready figure whose fonts match a LaTeX document.
fig = figure('Units', 'inches', 'Position', [1, 1, widthIn, heightIn], ...
    'Color', 'w');
try
    theme(fig, 'light');   % R2025a+: override the dark desktop theme
catch
end
set(fig, ...
    'DefaultAxesFontSize', 10, ...
    'DefaultTextFontSize', 10, ...
    'DefaultLegendFontSize', 9, ...
    'DefaultTextInterpreter', 'latex', ...
    'DefaultAxesTickLabelInterpreter', 'latex', ...
    'DefaultLegendInterpreter', 'latex');
end

function [h, ext] = plotCorridorTrajectory(ax, coeffs, waypoints, corridors)
% Draw corridors, the piecewise-quintic trajectory, portions outside each
% segment's assigned corridor, waypoints, and segment numbers.
% Returns legend handles h and data extents ext = [xmin xmax ymin ymax].
hold(ax, 'on');
nSeg = size(waypoints, 1) - 1;
tau  = linspace(0, 1, 1000);
iMid = round(numel(tau) / 2);
tol  = 1e-9;                     % avoid flagging points that touch a wall

trajColor = [0.00, 0.30, 0.60];  % dark blue
violColor = [0.85, 0.15, 0.10];  % red
fillColor = [0.92, 0.92, 0.92];  % light grey (opaque: clean vector export)
edgeColor = [0.45, 0.45, 0.45];

% Pass 1: corridor fills; Pass 2: dashed edges, so overlaps keep their edges.
for k = 1:nSeg
    b = corridors(k, :);
    hBox = patch(ax, b([1 2 2 1]), b([3 3 4 4]), fillColor, ...
        'EdgeColor', 'none');
    if k > 1, hBox.HandleVisibility = 'off'; else, h.box = hBox; end
end
for k = 1:nSeg
    b = corridors(k, :);
    plot(ax, b([1 2 2 1 1]), b([3 3 4 4 3]), '--', ...
        'Color', edgeColor, 'LineWidth', 0.7, 'HandleVisibility', 'off');
end

ext = [min(corridors(:,1)), max(corridors(:,2)), ...
       min(corridors(:,3)), max(corridors(:,4))];

for k = 1:nSeg
    cols = 12*(k-1) + (1:6);
    px = polyval(flip(coeffs(cols)), tau);
    py = polyval(flip(coeffs(cols + 6)), tau);

    hTraj = plot(ax, px, py, '-', 'Color', trajColor, 'LineWidth', 1.4);

    % Overlay the sampled points that leave this segment's corridor.
    b = corridors(k, :);
    out = px < b(1) - tol | px > b(2) + tol | ...
          py < b(3) - tol | py > b(4) + tol;
    vx = px; vy = py;
    vx(~out) = NaN; vy(~out) = NaN;
    plot(ax, vx, vy, '-', 'Color', violColor, 'LineWidth', 2.8, ...
        'HandleVisibility', 'off');

    % Segment number at the curve midpoint.
    text(ax, px(iMid), py(iMid), sprintf('%d', k), ...
        'FontSize', 8, 'HorizontalAlignment', 'center', ...
        'BackgroundColor', 'w', 'Margin', 0.5, 'EdgeColor', edgeColor);

    if k == 1, h.traj = hTraj; else, hTraj.HandleVisibility = 'off'; end
    ext = [min(ext(1), min(px)), max(ext(2), max(px)), ...
           min(ext(3), min(py)), max(ext(4), max(py))];
end

h.wp = plot(ax, waypoints(:,1), waypoints(:,2), 'o', ...
    'MarkerSize', 5, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');
h.viol = plot(ax, NaN, NaN, '-', 'Color', violColor, 'LineWidth', 2.8);

grid(ax, 'on');
box(ax, 'on');
ax.Layer = 'top';                % grid and ticks drawn above the fills
xlabel(ax, '$x$ position');
ylabel(ax, '$y$ position');
end

% %% Monomial vs. Chebyshev conditioning
% M    = chebToMono(5);
% Mblk = kron(eye(2*nSegments), M);   % one 6x6 block per axis per segment
% 
% Aeq   = result.Aeq;    H   = result.H;
% Aeq_c = Aeq*Mblk;      H_c = Mblk'*H*Mblk;
% m = size(Aeq, 1);
% KKT   = [H,   Aeq';   Aeq,   zeros(m)];
% KKT_c = [H_c, Aeq_c'; Aeq_c, zeros(m)];
% 
% fprintf('cond(Aeq): monomial %.1e   Chebyshev %.1e\n', cond(Aeq), cond(Aeq_c));
% fprintf('cond(KKT): monomial %.1e   Chebyshev %.1e (unscaled)\n', cond(KKT), cond(KKT_c));
% 
% % Same QP in the Chebyshev basis, using the final sampled constraint set
% opts = optimoptions('quadprog', 'Display', 'off');
% y = quadprog(H_c, zeros(size(H_c,1),1), result.A*Mblk, result.b, ...
%     Aeq_c, result.beq, [], [], [], opts);
% fprintf('Max coefficient difference: %.1e\n', max(abs(x - Mblk*y)));
% 
% function M = chebToMono(n)
%     % Column k+1: ascending monomial coefficients of T_k(2*tau - 1), k = 0..n.
%     M = zeros(n+1);
%     M(1,1) = 1;
%     M(1:2,2) = [-1; 2];
%     for k = 2:n
%         xs = 2*[0; M(1:end-1,k)] - M(:,k);
%         M(:,k+1) = 2*xs - M(:,k-1);
%     end
% end


% compare methods and runtime
nRuns = 10;

% Cases: {label, limits, method}. With no inequalities the method is
% irrelevant (one QP solve, no refinement), so 'adaptive' is just a placeholder.
cases = {
    'Equality only', limits([]), 'adaptive';
    'Adaptive',      limits,     'adaptive';
    'Uniform',       limits,     'uniform'
};

nCases = size(cases, 1);
times  = zeros(nRuns, nCases);
final  = cell(1, nCases);

for c = 1:nCases
    [label, lim, method] = cases{c, :};

    temp(waypoints, lim, goal, maxIterations, method);   % untimed warm-up

    for r = 1:nRuns
        [~, res] = temp(waypoints, lim, goal, maxIterations, method);
        times(r, c) = res.elapsedTime;
    end
    final{c} = res;   % QP solves, m, E, J are identical across runs

    fprintf('%-14s median %.4f s (min %.4f, max %.4f) | QP solves %d | m %d | E %.3e | J %.4f\n', ...
        label, median(times(:,c)), min(times(:,c)), max(times(:,c)), ...
        res.iterations, size(res.A, 1), res.maxViolation, res.fval);
end

% compare accuracy at various w
wVals   = [0.30, 0.20, 0.10, 0.05, 0.02];
methods = {'adaptive', 'uniform'};
nRuns   = 10;

rows = strings(numel(wVals), 1);
maxDJ = 0;

for i = 1:numel(wVals)
    w = wVals(i);
    corridors = [
        -w,   2+w, -w,   w;
        2-w,  2+w, -w,   1+w;
        -w,   2+w, 1-w,  1+w;
        -w,   w,   1-w,  2+w;
        -w,   2+w, 2-w,  2+w
        ];
limits = struct('segment', {}, 'type', {}, 'bound', {}, ...
    'sense', {}, 'interval', {}, 'axis', {});

axes = 'xxyy';
senses = {'lower', 'upper', 'lower', 'upper'};

for k = 1:nSegments
    for side = 1:4
        limits(end+1) = struct( ...
            'segment', k, ...
            'type', 'position', ...
            'bound', corridors(k,side), ...
            'sense', senses{side}, ...
            'interval', [0,1], ...
            'axis', axes(side));
    end
end

    cells = strings(1, 0);
    J = zeros(1, numel(methods));
    for m = 1:numel(methods)
        temp(waypoints, limits, goal, maxIterations, methods{m});  % warm-up
        t = zeros(nRuns, 1);
        for r = 1:nRuns
            [~, res] = temp(waypoints, limits, goal, maxIterations, methods{m});
            t(r) = res.elapsedTime;
        end
        dag = "";
        if ~res.success, dag = "$^\dagger$"; end
        cells(end+1:end+3) = [sprintf("%d%s", res.iterations, dag), ...
            sprintf("%d", size(res.A, 1)), ...
            sprintf("%.3f", median(t))];
        J(m) = res.fval;
    end
    maxDJ = max(maxDJ, abs(J(1) - J(2)) / abs(J(2)));
    rows(i) = sprintf("%.2f & %s & %.2f \\\\", w, strjoin(cells, " & "), J(2));
end

fprintf('%s\n', rows);
fprintf('Max relative J difference between routines: %.2e\n', maxDJ);