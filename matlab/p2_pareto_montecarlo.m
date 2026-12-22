%% DESRO P2 - Module 2: Pareto front + Monte Carlo accuracy analysis
%  Innovation 1: multi-objective trade-off  (size  vs  kappa_max  vs  deflection)
%  Innovation 3: positioning accuracy under manufacturing/assembly tolerances
%  Base MATLAB only. Runtime: Pareto ~1-3 min, Monte Carlo ~1-2 min.
%  Run orthoglide_p2.m first (validation); this file is self-contained.

clear; clc; close all;

%% 0. Shared parameters (same as orthoglide_p2.m)
S.a = 0.250; S.kapMax = 10; S.Fmag = 10; S.dMax = 0.1e-3; S.cosMin = 0.25; S.cl = 0.05;
S.nGrid = 7;
M.E = 2.1e11; M.Do = 0.020; M.Di = 0.016; M.Ab = pi/4*(M.Do^2 - M.Di^2);
M.ka = 5e7; M.kg = 5e8; M.kj = 2e7;

Lsel = 0.67;   % selected design (collision-free rails)
ssel = 0.02;

%% ===================== PART A: PARETO FRONT =====================
Lv = 0.40:0.01:1.00;  sv = -0.20:0.02:0.20;
[LL, SS] = ndgrid(Lv, sv);
nD = numel(LL);
SZ = inf(nD,1); KP = inf(nD,1); DF = inf(nD,1); CM = zeros(nD,1); RE = inf(nD,1);
fprintf('Pareto: evaluating %d designs...\n', nD); tic
for k = 1:nD
    R = evalDesign(LL(k), SS(k), S, M, S.nGrid);
    SZ(k) = R.size; KP(k) = R.kap; DF(k) = R.dmax; CM(k) = R.cmin; RE(k) = R.railEnd;
end
fprintf('done in %.1f s\n', toc);

valid = isfinite(SZ) & isfinite(KP) & CM >= S.cosMin & ...  % reachable, no serial sing.
        RE <= (SS(:) - S.a) - S.cl;                      % rails outside the cube
obj = [SZ KP DF];                                        % all to minimise
isPar = false(nD,1);
idxV = find(valid);
for a = idxV'
    dom = all(obj(idxV,:) <= obj(a,:), 2) & any(obj(idxV,:) < obj(a,:), 2);
    isPar(a) = ~any(dom);
end
feas = valid & KP <= S.kapMax & DF <= S.dMax;
fprintf('Valid: %d | Feasible (all specs): %d | Pareto-optimal: %d\n', ...
        nnz(valid), nnz(feas), nnz(isPar));

% Pareto table (sorted by size)
iP = find(isPar); [~, o] = sort(SZ(iP)); iP = iP(o);
TP = table(LL(iP)*1e3, SS(iP)*1e3, SZ(iP)*1e3, KP(iP), DF(iP)*1e3, feas(iP), ...
    'VariableNames', {'L_mm','offset_mm','size_mm','kappa_max','defl_max_mm','meets_specs'});
writetable(TP, 'p2_pareto.csv');
disp(TP(TP.meets_specs, :));

% Figure A1: size vs kappa, colour = deflection
fA = figure('Name','Pareto front','Color','w','Position',[100 100 1100 480]);
subplot(1,2,1);
scatter(SZ(valid)*1e3, KP(valid), 18, log10(DF(valid)*1e3), 'filled', ...
        'MarkerFaceAlpha', 0.35); hold on
scatter(SZ(isPar)*1e3, KP(isPar), 40, log10(DF(isPar)*1e3), 'filled', ...
        'MarkerEdgeColor', 'k');
yline(S.kapMax, 'r--', '\kappa = 10 (spec)', 'LineWidth', 1.5);
Rs = evalDesign(Lsel, ssel, S, M, S.nGrid);
plot(Rs.size*1e3, Rs.kap, 'rp', 'MarkerSize', 18, 'MarkerFaceColor', 'r');
set(gca, 'YScale', 'log'); grid on
cb = colorbar; cb.Label.String = 'log_{10}(\delta_{max} [mm])';
xlabel('Overall size [mm]'); ylabel('\kappa_{max} over workspace');
title('Pareto set (outlined), star = selected');

% Figure A2: feasible Pareto designs, size vs deflection
subplot(1,2,2);
ipf = iP(feas(iP));
plot(SZ(ipf)*1e3, DF(ipf)*1e3, 'o-', 'LineWidth', 1.5, 'MarkerFaceColor', 'b'); hold on
plot(Rs.size*1e3, Rs.dmax*1e3, 'rp', 'MarkerSize', 18, 'MarkerFaceColor', 'r');
yline(S.dMax*1e3, 'r--', '0.1 mm (spec)', 'LineWidth', 1.5);
grid on; xlabel('Overall size [mm]'); ylabel('\delta_{max} @ 10 N [mm]');
title('Feasible Pareto designs: compactness vs stiffness');
exportgraphics(fA, 'figA_pareto.png', 'Resolution', 200);

%% ===================== PART B: MONTE CARLO ACCURACY =====================
% Controller uses NOMINAL geometry (IGM) to command rho for target P.
% Real robot has errors -> actual P from FGM with perturbed geometry.
T.sL   = 10e-6;   % leg length error, 1 sigma [m]          (10 um)
T.sTh  = 1e-4;    % rail direction misalignment, 1 sigma [rad] (0.1 mm/m)
T.sO   = 10e-6;   % rail position offset, 1 sigma [m]      (10 um)
T.sRho = 5e-6;    % slider zero/encoder offset, 1 sigma [m] (5 um)
nMC  = 200;       % samples per workspace point
nW   = 7;         % workspace grid per axis (7^3 = 343 points)
rng(1);

g = linspace(-S.a, S.a, nW) + ssel;
[X, Y, Z] = ndgrid(g, g, g); Pw = [X(:) Y(:) Z(:)]; nP = size(Pw,1);

srcNames = {'All sources','Leg length','Rail angle','Rail offset','Slider zero'};
srcSets  = {{'L','th','o','rho'}, {'L'}, {'th'}, {'o'}, {'rho'}};
E95 = zeros(nP, numel(srcSets)); Emean = zeros(nP, numel(srcSets));
fprintf('Monte Carlo: %d points x %d samples x %d cases...\n', nP, nMC, numel(srcSets)); tic
for c = 1:numel(srcSets)
    for k = 1:nP
        p = Pw(k,:);
        rho = ikOrtho(p, Lsel);
        e = zeros(nMC,1);
        for m = 1:nMC
            [d, o, dr, Li] = perturbGeom(srcSets{c}, Lsel, T);
            pa = fkNewton(rho + dr, d, o, Li, p);
            e(m) = norm(pa - p);
        end
        E95(k,c) = prctile95(e); Emean(k,c) = mean(e);
    end
end
fprintf('done in %.1f s\n', toc);

TM = table(srcNames', 1e3*max(E95)', 1e3*mean(E95)', 1e3*mean(Emean)', ...
    'VariableNames', {'Error_source','max_95pct_mm','avg_95pct_mm','avg_mean_mm'});
disp(TM); writetable(TM, 'p2_montecarlo.csv');

% Figure B1: sensitivity bar chart
fB = figure('Name','Accuracy','Color','w','Position',[100 100 1100 480]);
subplot(1,2,1);
bar(categorical(srcNames(2:end), srcNames(2:end)), 1e3*max(E95(:,2:end)));
ylabel('Worst-case 95th-pct position error [mm]'); grid on
title('Sensitivity: which tolerance matters most');

% Figure B2: 3D map of 95th-percentile error (all sources)
subplot(1,2,2);
ePt = E95(:,1)*1e3;
eS  = sort(ePt); thr = eS(ceil(0.9*numel(eS)));      % top-10% threshold
lo = ePt < thr; hi = ~lo;
scatter3(Pw(lo,1)*1e3, Pw(lo,2)*1e3, Pw(lo,3)*1e3, 15, ePt(lo), 'filled', ...
         'MarkerFaceAlpha', 0.15, 'MarkerEdgeAlpha', 0.15); hold on
scatter3(Pw(hi,1)*1e3, Pw(hi,2)*1e3, Pw(hi,3)*1e3, 60 + 300*ePt(hi)/max(ePt), ...
         ePt(hi), 'filled', 'MarkerEdgeColor', 'k');
[~, iw] = max(ePt);
plot3(Pw(iw,1)*1e3, Pw(iw,2)*1e3, Pw(iw,3)*1e3, 'rp', 'MarkerSize', 24, ...
      'MarkerFaceColor', 'r');
text(Pw(iw,1)*1e3, Pw(iw,2)*1e3, Pw(iw,3)*1e3 - 60, ...
     sprintf('  worst: (%.0f, %.0f, %.0f) mm', 1e3*Pw(iw,:)), 'FontWeight', 'bold');
clim([0 max(ePt)]); cb = colorbar; cb.Label.String = '95th-pct error [mm]';
axis equal tight; grid on; view(-45, 20);
xlabel('x [mm]'); ylabel('y [mm]'); zlabel('z [mm]');
title(sprintf('95th-pct error: faded = lower 90%%, solid = top 10%% (max %.3f mm)', max(ePt)));
fprintf('Worst accuracy point: (%.0f, %.0f, %.0f) mm, error %.3f mm\n', ...
        1e3*Pw(iw,:), max(ePt));
exportgraphics(fB, 'figB_accuracy.png', 'Resolution', 200);

fprintf('\nSaved: p2_pareto.csv, p2_montecarlo.csv, figA_pareto.png, figB_accuracy.png\n');

%% ===================== Local functions =====================

function rho = ikOrtho(p, L)
r2 = L^2 - (sum(p.^2) - p.^2);
if any(r2 <= 0), rho = nan(1,3); else, rho = p - sqrt(r2); end
end

function R = evalDesign(L, s, S, M, n)
g = linspace(-S.a, S.a, n);
[X, Y, Z] = ndgrid(g, g, g);
P = [X(:) Y(:) Z(:)] + s; N = size(P,1);
R.kap = inf; R.dmax = inf; R.cmin = 0; R.size = inf; R.railEnd = inf;
kapAll = nan(N,1); dAll = nan(N,1); cAll = nan(N,1); rhoAll = nan(N,3);
for k = 1:N
    p = P(k,:); rho = ikOrtho(p, L);
    if any(isnan(rho)), return; end
    U = (repmat(p,3,1) - diag(rho)) / L; ue = diag(U);
    kapAll(k) = cond(U ./ ue);
    cl = L/(2*M.E*M.Ab) + ue.^2/M.ka + (1 - ue.^2)/M.kg + 1/M.kj;
    K = U' * diag(1./cl) * U;
    dAll(k) = S.Fmag / min(eig((K + K')/2));
    cAll(k) = min(ue); rhoAll(k,:) = rho;
end
R.kap = max(kapAll); R.dmax = max(dAll); R.cmin = min(cAll);
R.size = max(max(P) - min(rhoAll)); R.railEnd = max(rhoAll(:));
end

function [d, o, dr, Li] = perturbGeom(src, L, T)
% d: rows = actual rail unit directions; o: rows = rail offsets;
% dr: slider zero errors; Li: actual leg lengths
I = eye(3); d = I; o = zeros(3); dr = zeros(1,3); Li = L*ones(3,1);
for i = 1:3
    if any(strcmp(src,'th'))
        e = T.sTh*randn(1,3); e(i) = 0; v = I(i,:) + e; d(i,:) = v/norm(v);
    end
    if any(strcmp(src,'o'))
        e = T.sO*randn(1,3); e(i) = 0; o(i,:) = e;
    end
end
if any(strcmp(src,'rho')), dr = T.sRho*randn(1,3); end
if any(strcmp(src,'L')),   Li = L + T.sL*randn(3,1); end
end

function p = fkNewton(rho, d, o, Li, p0)
% Forward geometric model by Newton iteration: ||p - (o_i + rho_i d_i)|| = L_i
p = p0;
for it = 1:20
    B = o + rho(:) .* d;
    W = p - B;                       % 3x3, row i = p - B_i
    gres = sum(W.^2, 2) - Li.^2;
    if max(abs(gres)) < 1e-18, break; end
    p = p - (2*W \ gres)';
end
end

function q = prctile95(e)
% 95th percentile without Statistics Toolbox
e = sort(e); q = e(max(1, ceil(0.95*numel(e))));
end
