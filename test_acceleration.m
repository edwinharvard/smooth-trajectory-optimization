%% Acceleration-constraint example: adaptive vs uniform
% One segment from (0,0) to (1,1); |x''(t)|, |y''(t)| <= B on [0,1].
% Produces: a results table (LaTeX), a 3-panel figure (PDF), and an
% optional bound sweep table (LaTeX). Runtimes are medians of nRuns runs.

trajFun       = @temp;   % <-- use @temp if that is your current function
waypoints     = [0, 0; 1, 1];
goal          = 1e-3;
maxIterations = 100;
B             = 4.99;
nRuns         = 10;
doBoundSweep  = true;
sweepBounds   = [4.99, 4.9, 4.8, 4.7];  % a quintic cannot go below ~4.65 here

methods = {'adaptive', 'uniform'};
names   = {'Adaptive', 'Uniform'};

%% ---- Main comparison at B ------------------------------------------------
limits = makeAccelLimits(B);

% Equality-only baseline (no inequality rules).
[xFree, base] = timedRuns(trajFun, {waypoints, limits([]), goal, maxIterations, 'adaptive'}, nRuns);
baseE = max(accelViolation(xFree(1:6), B), accelViolation(xFree(7:12), B));

X = cell(1, 2); R = cell(1, 2); hist = cell(1, 2);
for k = 1:2
    [X{k}, R{k}, hist{k}] = timedRuns(trajFun, ...
        {waypoints, limits, goal, maxIterations, methods{k}}, nRuns);
    fprintf('%-8s | success %d | solves %d | m %d | median %.4f s | E %.3e | J %.4f\n', ...
        names{k}, R{k}.success, R{k}.iterations, size(R{k}.A, 1), ...
        R{k}.medianTime, R{k}.maxViolation, R{k}.fval);
    % Where the x-axis constraints were enforced (rules 1-2 are x upper/lower).
    isX = ismember([R{k}.info.constraint], [1, 2]);
    fprintf('          x-rule sample times: %s\n', mat2str(sort([R{k}.info(isX).time]), 4));
end

%% ---- Table: main results ------------------------------------------------
rows = {
    sprintf('Equality only & 1 & 0 & %.4f & %s & %.4f \\\\', ...
        base.medianTime, texSci(baseE), base.fval)
};
for k = 1:2
    rows{end+1} = sprintf('%s & %d & %d & %.4f & %s & %.4f \\\\', names{k}, ...
        R{k}.iterations, size(R{k}.A, 1), R{k}.medianTime, ...
        texSci(R{k}.maxViolation), R{k}.fval); %#ok<SAGROW>
end
printTable({'Routine & QP solves & $m$ & Time (s) & Final $E$ & $J$ \\'}, rows, 'l c c c c c', ...
    sprintf(['Acceleration example: one segment from $(0,0)$ to $(1,1)$ with ' ...
    '$|\\ddot x|,|\\ddot y|\\le %.2f$ ($\\epsilon = 10^{-3}$). Times are medians of %d runs ' ...
    'after one warm-up run. For the equality-only row, $E$ is measured against the ' ...
    'acceleration bounds.'], B, nRuns), 'tab:accel-results');

%% ---- Figure: acceleration profile, zoom at t = 0, convergence ------------
fig = makePaperFigure(6.5, 2.5);
tl  = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
tau = linspace(0, 1, 2000);

cFree  = [0.55, 0.55, 0.55];
cols   = {[0.00, 0.30, 0.60], [0.85, 0.33, 0.10]};
styles = {'-', '--'};
marks  = {'o', 's'};

accel = @(c, t) polyval([20*c(6), 12*c(5), 6*c(4), 2*c(3)], t);  % x-axis: c = x(1:6)

% (a) Full x-acceleration profile (y is identical by symmetry).
ax1 = nexttile(tl); hold(ax1, 'on');
h = gobjects(1, 4);
h(1) = plot(ax1, tau, accel(xFree(1:6), tau), ':', 'Color', cFree, 'LineWidth', 1.4);
for k = 1:2
    h(k+1) = plot(ax1, tau, accel(X{k}(1:6), tau), styles{k}, ...
        'Color', cols{k}, 'LineWidth', 1.4);
end
h(4) = yline(ax1, B, 'k-', 'LineWidth', 0.8);
yline(ax1, -B, 'k-', 'LineWidth', 0.8);
xlabel(ax1, 'Time $t$'); ylabel(ax1, '$\ddot{x}(t)$');
title(ax1, '(a) $x$-acceleration');
ylim(ax1, [-5.6, 5.6]); grid(ax1, 'on'); set(ax1, 'Box','on');

% (b) Zoom near t = 0, where the unconstrained profile exceeds the bound.
ax2 = nexttile(tl); hold(ax2, 'on');
tz = linspace(0, 0.08, 400);
plot(ax2, tz, accel(xFree(1:6), tz), ':', 'Color', cFree, 'LineWidth', 1.4);
for k = 1:2
    plot(ax2, tz, accel(X{k}(1:6), tz), styles{k}, 'Color', cols{k}, 'LineWidth', 1.4);
end
yline(ax2, B, 'k-', 'LineWidth', 0.8);
xlabel(ax2, 'Time $t$'); ylabel(ax2, '$\ddot{x}(t)$');
title(ax2, '(b) Zoom near $t=0$');
xlim(ax2, [0, 0.08]); ylim(ax2, [4.95, 5.005]); grid(ax2, 'on'); set(ax2,'Box', 'on');

% (c) Feasibility error after each QP solve, labelled with m.
ax3 = nexttile(tl); hold(ax3, 'on');
for k = 1:2
    Hk = hist{k};                         % columns: solve, m, E
    E  = Hk(:, 3); E(E <= 0) = NaN;       % log axis
    plot(ax3, Hk(:, 1), E, [styles{k}, marks{k}], 'Color', cols{k}, ...
        'MarkerFaceColor', cols{k}, 'MarkerSize', 4, 'LineWidth', 1.2);
    for i = 1:size(Hk, 1)
        text(ax3, Hk(i, 1), E(i)*1.6, sprintf('%d', Hk(i, 2)), ...
            'Color', cols{k}, 'FontSize', 7, 'HorizontalAlignment', 'center');
    end
end
yline(ax3, goal, 'k--', '$\epsilon$', 'Interpreter', 'latex', ...
    'LabelHorizontalAlignment', 'left', 'FontSize', 8);
set(ax3, 'YScale', 'log');
xlabel(ax3, 'QP solve'); ylabel(ax3, 'Feasibility error $E$');
title(ax3, '(c) Convergence (labels: $m$)');
xlim(ax3, [0.5, max(cellfun(@(H) size(H, 1), hist)) + 0.5]);
ylim(ax3, [5e-5, 0.05]); grid(ax3, 'on'); set(ax3,'Box', 'on');

lg = legend(ax1, h, {'Equality only', 'Adaptive', 'Uniform', 'Bound $\pm B$'}, ...
    'Orientation', 'horizontal');
lg.Layout.Tile = 'south';

exportgraphics(fig, 'acceleration_example.pdf', 'ContentType', 'vector');

%% ---- Optional: bound sweep --------------------------------------------
if doBoundSweep
    rows = {};
    for Bs = sweepBounds
        lim = makeAccelLimits(Bs);
        cells = {};
        for k = 1:2
            [~, r] = timedRuns(trajFun, {waypoints, lim, goal, maxIterations, methods{k}}, nRuns);
            dag = ''; if ~r.success, dag = '$^\dagger$'; end
            cells = [cells, {sprintf('%d%s', r.iterations, dag), ...
                sprintf('%d', size(r.A, 1)), sprintf('%.4f', r.medianTime)}]; %#ok<AGROW>
        end
        rows{end+1} = sprintf('%.2f & %s \\\\', Bs, strjoin(cells, ' & ')); %#ok<SAGROW>
    end
    header = {
        ' & \multicolumn{3}{c}{Adaptive} & \multicolumn{3}{c}{Uniform} \\'
        '\cline{2-4}\cline{5-7}'
        '$B$ & QP solves & $m$ & Time (s) & QP solves & $m$ & Time (s) \\'
    };
    printTable(header, rows, 'c ccc ccc', sprintf(['Effect of the acceleration bound $B$ ' ...
        '($\\epsilon = 10^{-3}$). Times are medians of %d runs.'], nRuns), 'tab:accel-sweep');
end


%% ===== Local functions (must stay at the end of the script) ==============

function limits = makeAccelLimits(B)
% |x''|, |y''| <= B over the whole single segment. Rule order:
% 1 = x upper, 2 = x lower, 3 = y upper, 4 = y lower.
    limits = struct('segment', {}, 'type', {}, 'bound', {}, ...
        'sense', {}, 'interval', {}, 'axis', {});
    axisNames = 'xy';
    for d = 1:2
        limits(end+1) = struct('segment', 1, 'type', 'acceleration', 'bound',  B, ...
            'sense', 'upper', 'interval', [0, 1], 'axis', axisNames(d)); %#ok<AGROW>
        limits(end+1) = struct('segment', 1, 'type', 'acceleration', 'bound', -B, ...
            'sense', 'lower', 'interval', [0, 1], 'axis', axisNames(d)); %#ok<AGROW>
    end
end

function [x, res, hist] = timedRuns(fun, args, nRuns)
% One untimed warm-up, then nRuns timed runs; returns the last run plus
% res.medianTime and the per-iteration history [solve, m, E].
    quietRun(fun, args);
    t = zeros(nRuns, 1);
    for r = 1:nRuns
        [x, res, hist] = quietRun(fun, args);
        t(r) = res.elapsedTime;
    end
    res.medianTime = median(t);
end

function [x, res, hist] = quietRun(fun, args)
% Run the solver without console output and parse its iteration log.
    x = []; res = [];
    out = evalc('[x, res] = fun(args{:});');
    tok = regexp(out, 'Iteration (\d+): (\d+) constraints, max violation = (\S+)', 'tokens');
    hist = zeros(numel(tok), 3);
    for i = 1:numel(tok)
        hist(i, :) = str2double(tok{i});
    end
end

function E = accelViolation(c, B)
% Exact violation of |p''(t)| <= B on [0,1] for ascending coefficients c.
    co = [20*c(6), 12*c(5), 6*c(4), 2*c(3)];
    d  = polyder(co);
    st = [];
    if any(d ~= 0)
        st = roots(d);
        st = real(st(abs(imag(st)) <= 1e-10));
        st = st(st > 0 & st < 1);
    end
    t = [0; st(:); 1];
    E = max(0, max(abs(polyval(co, t))) - B);
end

function s = texSci(v)
% Format a number as m.m x 10^{e} for LaTeX.
    if v == 0 || isnan(v)
        s = '$0$';
        return;
    end
    e = floor(log10(abs(v)));
    s = sprintf('$%.1f\\times10^{%d}$', v / 10^e, e);
end

function printTable(header, rows, colSpec, caption, label)
    lines = [{'\begin{table}[H]'; '\centering'; '\small'; ...
              ['\begin{tabular}{', colSpec, '}']; '\hline'}; header(:); {'\hline'}; ...
             rows(:); {'\hline'; '\end{tabular}'; ['\caption{', caption, '}']; ...
             ['\label{', label, '}']; '\end{table}'}];
    fprintf('\n%s\n', strjoin(lines, newline));
end

function fig = makePaperFigure(widthIn, heightIn)
% White, print-ready figure whose fonts match a LaTeX document.
    fig = figure('Units', 'inches', 'Position', [1, 1, widthIn, heightIn], 'Color', 'w');
    try
        theme(fig, 'light');
    catch
    end
    set(fig, 'DefaultAxesFontSize', 9, 'DefaultTextFontSize', 9, ...
        'DefaultLegendFontSize', 8, 'DefaultTextInterpreter', 'latex', ...
        'DefaultAxesTickLabelInterpreter', 'latex', 'DefaultLegendInterpreter', 'latex');
end