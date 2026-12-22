%% DESRO P2 - Quantitative comparison of 5 translational parallel architectures
%  Same specs for all: 500 mm cubic workspace, kappa <= 10 (normalised Jacobian),
%  smallest machine, 10 N load. Same rules for all:
%    - no rail / base / elbow inside the workspace cube + 50 mm clearance
%    - cos(leg, actuator direction) >= 0.25 (away from serial singularity)
%    - Delta: actuator rotation range <= 120 deg ; 3-UPU: leg stroke ratio <= 1.8
%  Stiffness = FIRST-ORDER load path, same actuator/joint stiffness everywhere:
%    Orthoglide, Linear Delta, 3-UPU : legs in tension/compression (axial)
%    Delta     : + bending of the upper arm (tube 40x3)
%    Tripteron : actuation force is normal to the planar leg -> link bending
%  (Full VJM with joint bearings is done only for the selected architecture.)
%  Base MATLAB only. Runtime ~3-8 min (Delta search dominates).

clear; clc; close all;

%% 1. Common parameters
Pm.a = 0.25; Pm.F = 10; Pm.kapMax = 10; Pm.cosMin = 0.25; Pm.cl = 0.05; Pm.dMax = 0.1e-3;
Pm.E  = 2.1e11; Pm.ka = 5e7; Pm.kj = 2e7;
Pm.At = pi/4*(0.025^2 - 0.021^2);  Pm.It = pi/64*(0.025^4 - 0.021^4);   % leg tube 25x2
Pm.Ia = pi/64*(0.040^4 - 0.034^4);                                       % Delta arm 40x3
Pm.al = [90 210 330]*pi/180;                                             % leg azimuths
nS = 7; nF = 11;                                                         % search / verify grids
names = {'Orthoglide','Linear Delta','Delta','Tripteron','3-UPU'};
best = cell(1,5); prm = cell(1,5);

%% 2. Searches (minimise bounding-box side, kappa <= 10, all rules)
tic
% --- Orthoglide (L, s)
bs = inf;
for L = 0.50:0.01:1.00
    for s = -0.20:0.02:0.20
        R = evalOrtho(L, s, nS, Pm);
        if R.ok && R.size < bs, bs = R.size; prm{1} = [L s]; end
    end
end
fprintf('Orthoglide done (%.0f s)\n', toc);
% --- Linear Delta, vertical rails (R, L)
bs = inf;
for Rr = 0.30:0.025:1.20
    for L = 0.30:0.025:1.60
        R = evalLinDelta(Rr, L, nS, Pm);
        if R.ok && R.size < bs, bs = R.size; prm{2} = [Rr L]; end
    end
end
fprintf('Linear Delta done (%.0f s)\n', toc);
% --- Delta, rotary (R, upper arm la, forearm lb, cube height z0)
bs = inf;
for Rr = 0.10:0.10:0.60
    for la = 0.20:0.05:0.80
        for lb = 0.40:0.10:1.40
            for z0 = -0.35:-0.05:-1.30
                R = evalDelta(Rr, la, lb, z0, nS, Pm);
                if R.ok && R.size < bs, bs = R.size; prm{3} = [Rr la lb z0]; end
            end
        end
    end
end
fprintf('Delta done (%.0f s)\n', toc);
% --- Tripteron (decoupled: geometry follows from clearance)
prm{4} = Pm.cl;
% --- 3-UPU (base radius R, cube centre depth h)
bs = inf;
for Rr = 0.20:0.025:1.50
    for h = 0.30:0.025:2.00
        R = evalUPU(Rr, h, nS, Pm);
        if R.ok && R.size < bs, bs = R.size; prm{5} = [Rr h]; end
    end
end
fprintf('3-UPU done (%.0f s)\n', toc);

%% 3. Fine verification of each winner
best{1} = evalOrtho(prm{1}(1), prm{1}(2), nF, Pm);
best{2} = evalLinDelta(prm{2}(1), prm{2}(2), nF, Pm);
best{3} = evalDelta(prm{3}(1), prm{3}(2), prm{3}(3), prm{3}(4), nF, Pm);
best{4} = evalTrip(prm{4}, nF, Pm);
best{5} = evalUPU(prm{5}(1), prm{5}(2), nF, Pm);

prmStr = {sprintf('L=%.0f, s=%.0f mm', 1e3*prm{1}), ...
          sprintf('R=%.0f, L=%.0f mm', 1e3*prm{2}), ...
          sprintf('R=%.0f, a=%.0f, b=%.0f, z0=%.0f mm', 1e3*prm{3}), ...
          sprintf('clearance %.0f mm', 1e3*prm{4}), ...
          sprintf('R=%.0f, h=%.0f mm', 1e3*prm{5})};
rngUnit = {'mm','mm','deg','mm','mm'};
side = zeros(5,1); vol = side; kmx = side; kmn = side; dmx = side; rng = side; okF = side;
for k = 1:5
    side(k) = best{k}.size; vol(k) = best{k}.vol; kmx(k) = best{k}.kmax;
    kmn(k) = best{k}.kmean; dmx(k) = best{k}.dmax; okF(k) = best{k}.ok;
    rng(k) = best{k}.rng * (1e3*(k ~= 3) + (k == 3));
end
T = table(names', prmStr', round(1e3*side), round(vol,2), round(kmx,2), round(kmn,2), ...
          round(rng,1), rngUnit', round(1e3*dmx,4), kmx <= Pm.kapMax, dmx <= Pm.dMax, logical(okF), ...
    'VariableNames', {'Architecture','Optimal_parameters','side_mm','volume_m3','kappa_max', ...
                      'kappa_mean','actuator_range','unit','defl_first_order_mm', ...
                      'kappa_ok','stiffness_ok','fine_grid_ok'});
disp(T); writetable(T, 'p2_architecture_comparison.csv');
fprintf(['Note: Orthoglide full VJM (joint bearings, bar bending) at L = %.0f mm: ', ...
         'see module 3 - the axial value above is a lower bound.\n'], 1e3*prm{1}(1));

%% 4. Figure F1 - bar charts
cat5 = categorical(names, names);
fF = figure('Name','Architecture comparison','Color','w','Position',[80 80 1250 700]);
subplot(2,2,1); bar(cat5, 1e3*side); grid on; ylabel('Bounding-box side [mm]');
title('Compactness (smaller = better)');
subplot(2,2,2); bar(cat5, vol); grid on; ylabel('Bounding volume [m^3]');
title('Footprint volume (smaller = better)');
subplot(2,2,3); bar(cat5, [kmx kmn]); grid on; ylabel('\kappa');
yline(Pm.kapMax, 'r--', '\kappa = 10'); legend('\kappa_{max}','\kappa_{mean}', 'Location','northwest');
title('Isotropy over the cube (smaller = better)');
subplot(2,2,4); b = bar(cat5, 1e3*dmx); b.FaceColor = 'flat';
b.CData(dmx >  Pm.dMax,:) = repmat([0.85 0.33 0.10], nnz(dmx >  Pm.dMax), 1);
b.CData(dmx <= Pm.dMax,:) = repmat([0.00 0.45 0.74], nnz(dmx <= Pm.dMax), 1);
set(gca, 'YScale', 'log'); grid on; yline(1e3*Pm.dMax, 'r--', '0.1 mm spec');
ylabel('\delta_{max} @10 N [mm] (first-order)'); title('Stiffness (orange = fails)');
exportgraphics(fF, 'figF_architecture_comparison.png', 'Resolution', 200);

%% 5. Figure F2 - sketches of the 5 optimised robots at the workspace centre
fS = figure('Name','Sketches','Color','w','Position',[50 120 1500 360]);
for k = 1:5
    ax = subplot(1,5,k); hold(ax,'on'); grid(ax,'on');
    sketch(ax, k, prm{k}, Pm);
    axis(ax,'equal'); view(ax, 135, 20); title(ax, names{k});
    xlabel(ax,'x'); ylabel(ax,'y'); zlabel(ax,'z');
end
exportgraphics(fS, 'figF2_architecture_sketches.png', 'Resolution', 200);
fprintf('Saved: p2_architecture_comparison.csv, figF_architecture_comparison.png, figF2_architecture_sketches.png\n');

%% ===================== Local functions =====================

function P = gridPts(c, n, a)
g = linspace(-a, a, n); [X,Y,Z] = ndgrid(g,g,g); P = [X(:) Y(:) Z(:)] + c;
end

function C = cubeCorners(c, a)
C = c + a*[-1 -1 -1; -1 -1 1; -1 1 -1; -1 1 1; 1 -1 -1; 1 -1 1; 1 1 -1; 1 1 1];
end

function R = emptyR()
R = struct('ok',false,'kmax',inf,'kmean',inf,'dmax',inf,'rng',inf,'size',inf,'vol',inf);
end

function R = finish(R, ks, ds, rngv, pts)
ext = max(pts) - min(pts);
R.kmax = max(ks); R.kmean = mean(ks); R.dmax = max(ds); R.rng = rngv;
R.size = max(ext); R.vol = prod(ext);
end

function d = deflAx(U, ue, legc, Pm)
c = legc(:) + ue(:).^2/Pm.ka + 1/Pm.kj;
K = U' * diag(1./c) * U;
d = Pm.F / min(eig((K + K')/2));
end

% ---------- Orthoglide ----------
function R = evalOrtho(L, s, n, Pm)
R = emptyR(); a = Pm.a; P = gridPts(s*[1 1 1], n, a); N = size(P,1);
ks = zeros(N,1); ds = ks; RH = zeros(N,3);
for k = 1:N
    p = P(k,:); r2 = L^2 - (sum(p.^2) - p.^2);
    if any(r2 <= 0), return; end
    rho = p - sqrt(r2); U = (repmat(p,3,1) - diag(rho)) / L; ue = diag(U);
    if min(ue) < Pm.cosMin, return; end
    ks(k) = cond(U ./ ue); ds(k) = deflAx(U, ue, L/(2*Pm.E*Pm.At), Pm); RH(k,:) = rho;
end
if max(RH(:)) > (s - a) - Pm.cl, return; end          % rail end must stay outside cube
pts = [cubeCorners(s*[1 1 1], a); diag(min(RH)); diag(max(RH))];
R = finish(R, ks, ds, max(max(RH) - min(RH)), pts);
R.ok = R.kmax <= Pm.kapMax;
end

% ---------- Linear Delta (vertical rails) ----------
function R = evalLinDelta(Rr, L, n, Pm)
R = emptyR(); a = Pm.a;
A = [Rr*cos(Pm.al') Rr*sin(Pm.al')];
if any(max(abs(A), [], 2) < a + Pm.cl), return; end    % rails outside cube footprint
P = gridPts([0 0 0], n, a); N = size(P,1); ks = zeros(N,1); ds = ks; H = zeros(N,3);
for k = 1:N
    p = P(k,:); d = p(1:2) - A; r2 = L^2 - sum(d.^2, 2);
    if any(r2 <= 0), return; end
    h = p(3) + sqrt(r2); B = [A h]; U = (p - B) / L; ue = -U(:,3);
    if min(ue) < Pm.cosMin, return; end
    ks(k) = cond(U ./ ue); ds(k) = deflAx(U, ue, L/(2*Pm.E*Pm.At), Pm); H(k,:) = h';
end
pts = [cubeCorners([0 0 0], a); [A min(H)']; [A max(H)']];
R = finish(R, ks, ds, max(max(H) - min(H)), pts);
R.ok = R.kmax <= Pm.kapMax;
end

% ---------- Delta (rotary actuators) ----------
function [El, t, ok] = deltaLeg(p, Ai, Wi, la, lb)
k3 = [0 0 1]; d = p - Ai; e = -2*la*(d*Wi'); f = 2*la*d(3);
g = lb^2 - d*d' - la^2; m = hypot(e, f); ok = m > 1e-12 && abs(g) <= m;
El = nan(1,3); t = nan;
if ~ok, return; end
b0 = atan2(f, e); t1 = b0 + acos(g/m); t2 = b0 - acos(g/m);
if cos(t1) >= cos(t2), t = t1; else, t = t2; end           % elbow outwards
El = Ai + la*(cos(t)*Wi - sin(t)*k3);
end

function R = evalDelta(Rr, la, lb, z0, n, Pm)
R = emptyR(); a = Pm.a; cl = Pm.cl;
if z0 + a > -cl, return; end                               % base above the cube
W = [cos(Pm.al') sin(Pm.al') zeros(3,1)]; Tt = [-sin(Pm.al') cos(Pm.al') zeros(3,1)];
A = Rr*W; k3 = [0 0 1];
P = gridPts([0 0 z0], n, a); N = size(P,1); ks = zeros(N,1); ds = ks; TH = zeros(N,3);
EL = zeros(3*N,3);
for k = 1:N
    p = P(k,:); U = zeros(3); ue = zeros(3,1); legc = zeros(3,1);
    for i = 1:3
        [El, t, ok] = deltaLeg(p, A(i,:), W(i,:), la, lb);
        if ~ok, return; end
        if all(abs(El(1:2)) < a + cl) && abs(El(3) - z0) < a + cl, return; end  % elbow in cube
        u = (p - El)/lb; dE = -sin(t)*W(i,:) - cos(t)*k3;
        U(i,:) = u; ue(i) = u*dE'; TH(k,i) = t; EL(3*(k-1)+i,:) = El;
        legc(i) = lb/(2*Pm.E*Pm.At) + ((u*dE')^2 + (u*Tt(i,:)')^2) * la^3/(3*Pm.E*Pm.Ia);
    end
    if min(abs(ue)) < Pm.cosMin, return; end
    ks(k) = cond(U ./ ue); ds(k) = deflAx(U, ue, legc, Pm);
end
rngDeg = max(max(TH) - min(TH)) * 180/pi;
if rngDeg > 120, return; end
pts = [cubeCorners([0 0 z0], a); A; EL];
R = finish(R, ks, ds, rngDeg, pts);
R.ok = R.kmax <= Pm.kapMax;
end

% ---------- Tripteron (decoupled, kappa = 1) ----------
function R = evalTrip(cl, n, Pm)
R = emptyR(); a = Pm.a; Rmax = sqrt(2)*(2*a + cl); l = 0.525*Rmax;
P = gridPts([0 0 0], n, a); N = size(P,1); ds = zeros(N,1); EL = zeros(3*N,3);
EIt = Pm.E*2*Pm.It;                                     % two tubes per link
for k = 1:N
    p = P(k,:); c = zeros(3,1);
    for i = 1:3
        j = mod(i,3) + 1; kk = mod(i+1,3) + 1;
        q = [-a-cl, -a-cl]; v = [p(j) p(kk)] - q; r = norm(v);
        ang = atan2(v(2), v(1)); cc = acos(min(1, r/(2*l)));
        e2 = q + l*[cos(ang - cc), sin(ang - cc)];
        El = zeros(1,3); El(i) = p(i); El(j) = e2(1); El(kk) = e2(2); EL(3*(k-1)+i,:) = El;
        c(i) = 1/Pm.ka + 1/Pm.kj + r^3/(3*EIt);         % out-of-plane bending of the chain
    end
    ds(k) = Pm.F * max(c);
end
pts = [cubeCorners([0 0 0], a); EL];
R = finish(R, ones(N,1), ds, 2*a, pts);
R.ok = true;
end

% ---------- 3-UPU ----------
function R = evalUPU(Rr, h, n, Pm)
R = emptyR(); a = Pm.a;
if -h + a > -Pm.cl, return; end                           % base above the cube
A = [Rr*cos(Pm.al') Rr*sin(Pm.al') zeros(3,1)];
P = gridPts([0 0 -h], n, a); N = size(P,1); ks = zeros(N,1); ds = ks; LL = zeros(N,3);
for k = 1:N
    D = P(k,:) - A; l = sqrt(sum(D.^2, 2)); U = D ./ l;
    ks(k) = cond(U); ds(k) = deflAx(U, ones(3,1), zeros(3,1), Pm); LL(k,:) = l';
end
if max(max(LL) ./ min(LL)) > 1.8, return; end             % telescopic stroke ratio
pts = [cubeCorners([0 0 -h], a); A];
R = finish(R, ks, ds, max(max(LL) - min(LL)), pts);
R.ok = R.kmax <= Pm.kapMax;
end

% ---------- Sketches ----------
function drawCube(ax, c, a)
V = c + a*[-1 -1 -1; 1 -1 -1; 1 1 -1; -1 1 -1; -1 -1 1; 1 -1 1; 1 1 1; -1 1 1];
Ed = [1 2;2 3;3 4;4 1;5 6;6 7;7 8;8 5;1 5;2 6;3 7;4 8];
for k = 1:12, q = V(Ed(k,:),:); plot3(ax, q(:,1), q(:,2), q(:,3), 'k:'); end
end

function ln(ax, P1, P2, col, w)
plot3(ax, [P1(1) P2(1)], [P1(2) P2(2)], [P1(3) P2(3)], '-', 'Color', col, 'LineWidth', w);
end

function sketch(ax, k, pr, Pm)
a = Pm.a; cols = lines(3); gr = [.55 .55 .55];
switch k
    case 1  % Orthoglide
        L = pr(1); s = pr(2); c = s*[1 1 1]; drawCube(ax, c, a);
        P = gridPts(c, 5, a); RH = zeros(size(P,1),3);
        for j = 1:size(P,1), p = P(j,:); RH(j,:) = p - sqrt(L^2 - (sum(p.^2) - p.^2)); end
        rho = c - sqrt(L^2 - (sum(c.^2) - c.^2)); E3 = eye(3);
        for i = 1:3
            ln(ax, min(RH(:,i))*E3(i,:), max(RH(:,i))*E3(i,:), gr, 5);
            ln(ax, rho(i)*E3(i,:), c, cols(i,:), 2.5);
        end
        plot3(ax, c(1), c(2), c(3), 'ko', 'MarkerFaceColor', 'y');
    case 2  % Linear Delta
        Rr = pr(1); L = pr(2); c = [0 0 0]; drawCube(ax, c, a);
        A = [Rr*cos(Pm.al') Rr*sin(Pm.al')];
        P = gridPts(c, 5, a); H = zeros(size(P,1),3);
        for j = 1:size(P,1), H(j,:) = (P(j,3) + sqrt(L^2 - sum((P(j,1:2) - A).^2, 2)))'; end
        for i = 1:3
            ln(ax, [A(i,:) min(H(:,i))], [A(i,:) max(H(:,i))], gr, 5);
            hc = sqrt(L^2 - sum(A(i,:).^2)); ln(ax, [A(i,:) hc], c, cols(i,:), 2.5);
        end
        plot3(ax, 0, 0, 0, 'ko', 'MarkerFaceColor', 'y');
    case 3  % Delta
        Rr = pr(1); la = pr(2); lb = pr(3); z0 = pr(4); c = [0 0 z0]; drawCube(ax, c, a);
        W = [cos(Pm.al') sin(Pm.al') zeros(3,1)]; A = Rr*W;
        fill3(ax, A(:,1), A(:,2), A(:,3), [.85 .85 .85]);
        for i = 1:3
            El = deltaLeg(c, A(i,:), W(i,:), la, lb);
            ln(ax, A(i,:), El, gr, 5); ln(ax, El, c, cols(i,:), 2.5);
        end
        plot3(ax, c(1), c(2), c(3), 'ko', 'MarkerFaceColor', 'y');
    case 4  % Tripteron
        cl = pr; c = [0 0 0]; drawCube(ax, c, a); l = 0.525*sqrt(2)*(2*a + cl);
        for i = 1:3
            j = mod(i,3) + 1; kk = mod(i+1,3) + 1;
            rail0 = zeros(1,3); rail0(j) = -a-cl; rail0(kk) = -a-cl;
            r1 = rail0; r1(i) = -a; r2 = rail0; r2(i) = a; ln(ax, r1, r2, gr, 5);
            q = [-a-cl -a-cl]; v = -q; r = norm(v); ang = atan2(v(2), v(1));
            cc = acos(min(1, r/(2*l))); e2 = q + l*[cos(ang - cc), sin(ang - cc)];
            S0 = rail0; S0(i) = 0; El = zeros(1,3); El(j) = e2(1); El(kk) = e2(2);
            ln(ax, S0, El, cols(i,:), 2.5); ln(ax, El, c, cols(i,:), 2.5);
        end
        plot3(ax, 0, 0, 0, 'ko', 'MarkerFaceColor', 'y');
    case 5  % 3-UPU
        Rr = pr(1); h = pr(2); c = [0 0 -h]; drawCube(ax, c, a);
        A = [Rr*cos(Pm.al') Rr*sin(Pm.al') zeros(3,1)];
        fill3(ax, A(:,1), A(:,2), A(:,3), [.85 .85 .85]);
        for i = 1:3, ln(ax, A(i,:), c, cols(i,:), 3); end
        plot3(ax, c(1), c(2), c(3), 'ko', 'MarkerFaceColor', 'y');
end
end
