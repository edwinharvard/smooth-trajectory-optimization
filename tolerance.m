%% Tolerance sensitivity: adaptive vs uniform at a fixed corridor width
% Requires in the workspace: waypoints, maxIterations, and your function that
% turns a corridors matrix into the limits structure array (see below).
% Prints a complete LaTeX table and saves the raw numbers to a .mat file.

w       = 0.05;                       % fixed corridor half-width
epsVals = [1e-3, 1e-4, 1e-5, 1e-6];   % feasibility tolerances to compare
methods = {'adaptive', 'uniform'};
nRuns   = 10;                         % timed runs per case (median reported)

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

corridors = [
    -w,   2+w, -w,   w;       % Right along y = 0
    2-w,  2+w, -w,   1+w;     % Up along x = 2
    -w,   2+w, 1-w,  1+w;     % Left along y = 1
    -w,   w,   1-w,  2+w;     % Up along x = 0
    -w,   2+w, 2-w,  2+w      % Right along y = 2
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
end  % <-- replace with your existing construction

nE = numel(epsVals);
nM = numel(methods);
solves = zeros(nE, nM);
m      = zeros(nE, nM);
tMed   = zeros(nE, nM);
Efin   = zeros(nE, nM);
J      = nan(nE, nM);
ok     = false(nE, nM);

for i = 1:nE
    for k = 1:nM
        args = {waypoints, limits, epsVals(i), maxIterations, methods{k}};

        quietRun(args);                          % untimed warm-up
        t = zeros(nRuns, 1);
        for r = 1:nRuns
            res = quietRun(args);
            t(r) = res.elapsedTime;
        end

        solves(i,k) = res.iterations;
        m(i,k)      = size(res.A, 1);
        tMed(i,k)   = median(t);
        Efin(i,k)   = res.maxViolation;
        ok(i,k)     = res.success;
        if res.success
            J(i,k) = res.fval;
        else
            fprintf('  eps=%.0e %s failed: %s\n', epsVals(i), methods{k}, res.message);
        end

        fprintf('eps=%.0e %-8s | solves %3d | m %6d | median %.4f s | E %.2e\n', ...
            epsVals(i), methods{k}, solves(i,k), m(i,k), tMed(i,k), Efin(i,k));
    end
end

save('tolerance_results.mat', 'w', 'epsVals', 'methods', 'nRuns', ...
    'solves', 'm', 'tMed', 'Efin', 'J', 'ok');

%% ---- Print the LaTeX table ------------------------------------------------
lines = {
    '\begin{table}[H]'
    '\centering'
    '\small'
    '\setlength{\tabcolsep}{5pt}'
    '\begin{tabular}{c ccc ccc c}'
    '\hline'
    ' & \multicolumn{3}{c}{Adaptive} & \multicolumn{3}{c}{Uniform} & \\'
    '\cline{2-4}\cline{5-7}'
    '$\epsilon$ & QP solves & $m$ & Time (s) & QP solves & $m$ & Time (s) & $m_{\mathrm{U}}/m_{\mathrm{A}}$ \\'
    '\hline'
};

for i = 1:nE
    cells = cell(1, 0);
    for k = 1:nM
        dag = '';
        if ~ok(i,k), dag = '$^\dagger$'; end
        cells = [cells, {sprintf('%d%s', solves(i,k), dag), ...
                         sprintf('%d', m(i,k)), ...
                         sprintf('%.3f', tMed(i,k))}]; %#ok<AGROW>
    end
    epsTex = sprintf('$10^{%d}$', round(log10(epsVals(i))));
    ratio  = sprintf('%.0f', m(i,2) / m(i,1));
    lines{end+1} = [epsTex, ' & ', strjoin(cells, ' & '), ' & ', ratio, ' \\']; %#ok<SAGROW>
end

if all(ok(:))
    failNote = 'All runs reached $E \le \epsilon$.';
else
    failNote = 'Runs marked $^\dagger$ did not reach $E \le \epsilon$.';
end

lines = [lines; {
    '\hline'
    '\end{tabular}'
    ['\caption{Effect of the feasibility tolerance $\epsilon$ at corridor half-width $w = ', ...
        sprintf('%.2f', w), '$. Times are medians of ', sprintf('%d', nRuns), ...
        ' runs after one warm-up run and exclude matrix assembly. ', failNote, '}']
    '\label{tab:eps-sweep}'
    '\end{table}'
}];

fprintf('\n%s\n', strjoin(lines, newline));


%% ===== Local function (must stay at the end of the script) ================
function res = quietRun(args)
% Run trajectory2d without its per-iteration console output.
    res = [];
    evalc('[~, res] = temp(args{:});');
end