%% DESRO P2 - run every module, then print ONE short summary
%  Put this file in the same folder as the 5 module files and run:
%     in MATLAB:            run_all
%     in a terminal (cmd): matlab -batch "run_all"
%  Full log  -> run_all_log.txt   (everything, for you)
%  Summary   -> SUMMARY.txt       (short: paste only this into the chat)

function run_all
modules = {'orthoglide_p2', 'p2_pareto_montecarlo', 'p2_stiffness_vjm', ...
           'p2_rail_angle', 'p2_architecture_comparison'};
if exist('run_all_log.txt', 'file'), delete('run_all_log.txt'); end
diary('run_all_log.txt'); diary on
status = cell(numel(modules), 1); tAll = tic;
for k = 1:numel(modules)
    fprintf('\n================ %s ================\n', modules{k});
    t = tic;
    try
        runOne(modules{k});
        status{k} = sprintf('OK (%.0f s)', toc(t));
    catch err
        status{k} = sprintf('ERROR: %s (line %d)', err.message, errLine(err));
    end
    close all force
end
diary off
writeSummary(modules, status, toc(tAll));
end

function runOne(name)
% runs a module in its own workspace, so its "clear" cannot wipe this runner
run([name '.m']);
end

function n = errLine(err)
n = 0; if ~isempty(err.stack), n = err.stack(1).line; end
end

function writeSummary(modules, status, tAll)
fid = fopen('SUMMARY.txt', 'w');
o = @(varargin) both(fid, varargin{:});
o('DESRO P2 SUMMARY  (%s, total %.0f s)\n', char(datetime('now','Format','yyyy-MM-dd HH:mm')), tAll);
for k = 1:numel(modules), o('  %-28s %s\n', modules{k}, status{k}); end

% ---- Module 1: final design
if isfile('p2_design.csv')
    T = readtable('p2_design.csv');
    L = T.L_mm(1)/1e3; s = T.offset_mm(1)/1e3; a = 0.25;
    g = linspace(-a, a, 21) + s; rmax = -inf;
    for y = g, for z = g, rmax = max(rmax, (s + a) - sqrt(L^2 - y^2 - z^2)); end, end
    o('\n[M1] L=%g mm s=%g mm | size %.0f mm | stroke %.0f mm | kappa_max %.2f | defl(axial) %.4f mm\n', ...
      T.L_mm(1), T.offset_mm(1), T.size_mm(1), T.stroke_mm(1), T.kappa_max(1), T.defl_max_mm(1));
    o('     rail end %.0f mm vs cube face %.0f mm -> clearance %.0f mm\n', 1e3*rmax, 1e3*(s - a), 1e3*((s - a) - rmax));
end
% ---- Module 2: Pareto + Monte Carlo
if isfile('p2_pareto.csv')
    T = readtable('p2_pareto.csv');
    o('[M2] Pareto designs: %d, smallest feasible side %.0f mm\n', height(T), min(T.size_mm(T.kappa_max <= 10 & T.defl_max_mm <= 0.1)));
end
if isfile('p2_montecarlo.csv')
    T = readtable('p2_montecarlo.csv');
    for k = 1:height(T), o('     MC %-12s worst95 %.3f mm | avg95 %.3f mm\n', T.Error_source{k}, T.max_95pct_mm(k), T.avg_95pct_mm(k)); end
end
% ---- Module 3: VJM stiffness
if isfile('p2_stiffness_summary.csv')
    T = readtable('p2_stiffness_summary.csv');
    for k = 1:height(T), o('[M3] %-24s %.4f mm\n', T.Model{k}, T.max_defl_mm(k)); end
end
if isfile('p2_stiffness_fixes.csv')
    T = readtable('p2_stiffness_fixes.csv'); line = '     fixes:';
    for k = 1:height(T), line = sprintf('%s %s=%.3f', line, T.Case{k}, T.max_defl_mm(k)); end
    o('%s mm\n', line);
end
% ---- Module 4: rail angle
if isfile('p2_rail_angle.csv')
    T = readtable('p2_rail_angle.csv'); T = T(~isnan(T.side_mm), :);
    [~, ib] = min(T.side_mm); [~, io] = min(abs(T.psi_deg - 54.7356));
    o('[M4] best psi %.1f deg: side %.0f mm kappa %.2f | orthogonal: side %.0f mm kappa %.2f\n', ...
      T.psi_deg(ib), T.side_mm(ib), T.kappa_max(ib), T.side_mm(io), T.kappa_max(io));
    line = '     psi:side/kappa';
    for k = 1:height(T), line = sprintf('%s %.1f:%.0f/%.1f', line, T.psi_deg(k), T.side_mm(k), T.kappa_max(k)); end
    o('%s\n', line);
end
% ---- Module 5: architecture comparison
if isfile('p2_architecture_comparison.csv')
    T = readtable('p2_architecture_comparison.csv');
    for k = 1:height(T)
        o('[M5] %-13s side %4.0f mm | vol %.2f m3 | kappa %.2f/%.2f | defl %.4f mm\n', ...
          T.Architecture{k}, T.side_mm(k), T.volume_m3(k), T.kappa_max(k), T.kappa_mean(k), T.defl_first_order_mm(k));
    end
end
fclose(fid);
fprintf('\nSUMMARY.txt written - paste its content into the chat.\n');
end

function both(fid, varargin)
fprintf(varargin{:}); fprintf(fid, varargin{:});
end
