%% DESRO P2 - Module 4: Is the orthogonal rail layout optimal?
%  Innovation 4. Rails are tilted symmetrically about the diagonal n=(1,1,1)/sqrt(3):
%      d_i(psi) = cos(psi)*n + sin(psi)*m_i      (m_i = unit projection of e_i on plane perp. n)
%  psi = acos(1/sqrt(3)) = 54.74 deg  ->  d_i = e_i  (orthogonal Orthoglide)
%  psi <  54.74 deg  ->  rails closer to the diagonal (towards a linear-Delta layout)
%  For each psi: find the smallest machine (L, s) meeting kappa<=10, delta<=0.1 mm (axial
%  model), cos(leg,rail)>=0.25, rails outside the cube (+50 mm), then verify on a fine grid.
%  Base MATLAB only. Runtime ~3-8 min.

clear; clc; close all;

%% 1. Specs and parameters (same as module 1)
S.a = 0.250; S.kapMax = 10; S.Fmag = 10; S.dMax = 0.1e-3; S.cosMin = 0.25; S.cl = 0.05;
M.E = 2.1e11; M.Ab = pi/4*(0.020^2 - 0.016^2); M.ka = 5e7; M.kg = 5e8; M.kj = 2e7;
psiOrtho = acosd(1/sqrt(3));
psiv = unique([25:2.5:70, psiOrtho]);     % rail tilt angles [deg]
Lc = 0.40:0.02:1.10;  sc = -0.20:0.04:0.20;  % coarse grid
nG = 7; nF = 15;                              % workspace grids (search / verify)

%% 2. Sweep
np = numel(psiv);
Res = nan(np, 8);   % [psi L s side vol stroke kapFine okFine]
fprintf('Sweeping %d rail angles...\n', np); tic
for k = 1:np
    psi = psiv(k);
    best = []; bestSize = inf;
    for L = Lc                                 % coarse search
        for s = sc
            R = evalPsi(psi, L, s, S, M, nG);
            if R.ok && R.size < bestSize, best = [L s]; bestSize = R.size; end
        end
    end
    if isempty(best), fprintf('  psi %5.2f: no feasible design\n', psi); continue; end
    b0 = best;
    for L = b0(1)-0.02 : 0.01 : b0(1)+0.02     % local refinement around coarse optimum
        for s = b0(2)-0.04 : 0.02 : b0(2)+0.04
            R = evalPsi(psi, L, s, S, M, nG);
            if R.ok && R.size < bestSize, best = [L s]; bestSize = R.size; end
        end
    end
    Rf = evalPsi(psi, best(1), best(2), S, M, nF);   % fine verification
    Res(k,:) = [psi best Rf.size Rf.vol Rf.stroke Rf.kap Rf.ok];
    fprintf('  psi %5.2f deg: L = %3.0f mm, s = %+4.0f mm, side = %4.0f mm, kappa = %.2f, fine %s\n', ...
            psi, 1e3*best(1), 1e3*best(2), 1e3*Rf.size, Rf.kap, string(Rf.ok));
end
fprintf('done in %.1f s\n', toc);

T = array2table([Res(:,1) 1e3*Res(:,2:4) Res(:,5) 1e3*Res(:,6) Res(:,7) Res(:,8)], ...
    'VariableNames', {'psi_deg','L_mm','s_mm','side_mm','volume_m3','stroke_mm','kappa_max','fine_ok'});
writetable(T, 'p2_rail_angle.csv'); disp(T);

ok = Res(:,8) == 1;
[~, ib] = min(Res(:,4) + 1e9*~ok);
io = find(abs(Res(:,1) - psiOrtho) < 1e-6);
fprintf('\nBest tilt: psi = %.1f deg -> side %.0f mm, volume %.3f m3, stroke %.0f mm\n', ...
        Res(ib,1), 1e3*Res(ib,4), Res(ib,5), 1e3*Res(ib,6));
fprintf('Orthogonal: psi = %.2f deg -> side %.0f mm, volume %.3f m3, stroke %.0f mm\n', ...
        Res(io,1), 1e3*Res(io,4), Res(io,5), 1e3*Res(io,6));
fprintf('Gain: side %.1f %%, volume %.1f %%, stroke %+.1f %%\n', ...
        100*(1 - Res(ib,4)/Res(io,4)), 100*(1 - Res(ib,5)/Res(io,5)), ...
        100*(Res(ib,6)/Res(io,6) - 1));

%% 3. Figure E1 - size, volume and stroke vs rail tilt
fE = figure('Name','Rail angle study','Color','w','Position',[100 100 1200 450]);
subplot(1,2,1);
yyaxis left;  plot(Res(ok,1), 1e3*Res(ok,4), 'o-', 'LineWidth', 1.5); ylabel('Machine side [mm]');
yyaxis right; plot(Res(ok,1), Res(ok,5), 's--', 'LineWidth', 1.2); ylabel('Bounding volume [m^3]');
xline(psiOrtho, 'k--', 'Orthogonal (Orthoglide)', 'LineWidth', 1.2);
xline(Res(ib,1), 'r-', sprintf('Best %.1f^\\circ', Res(ib,1)), 'LineWidth', 1.5);
grid on; xlabel('Rail tilt \psi from diagonal [deg]');
title('Smallest feasible machine vs rail tilt');
subplot(1,2,2);
yyaxis left;  plot(Res(ok,1), 1e3*Res(ok,6), 'o-', 'LineWidth', 1.5); ylabel('Rail stroke [mm]');
yyaxis right; plot(Res(ok,1), 1e3*Res(ok,2), 's--', 'LineWidth', 1.2); ylabel('Leg length L [mm]');
xline(psiOrtho, 'k--', 'Orthogonal', 'LineWidth', 1.2);
xline(Res(ib,1), 'r-', 'Best', 'LineWidth', 1.5);
grid on; xlabel('Rail tilt \psi from diagonal [deg]');
title('Rail stroke and leg length at the optimum');
exportgraphics(fE, 'figE_rail_angle.png', 'Resolution', 200);

%% 4. Figure E2 - the two robots side by side (same scale)
fR = figure('Name','Robots','Color','w','Position',[100 100 1200 520]);
cases = [ib io]; ttl = {'Tilted rails (best)', 'Orthogonal rails'};
for c = 1:2
    ax = subplot(1,2,c);
    r = cases(c); drawPsiRobot(ax, Res(r,1), Res(r,2), Res(r,3), S.a);
    title(ax, sprintf('%s: \\psi = %.1f^\\circ, L = %.0f mm, side = %.0f mm', ...
          ttl{c}, Res(r,1), 1e3*Res(r,2), 1e3*Res(r,4)));
end
exportgraphics(fR, 'figE2_robots.png', 'Resolution', 200);
fprintf('\nSaved: p2_rail_angle.csv, figE_rail_angle.png, figE2_robots.png\n');

%% ===================== Local functions =====================

function D = rails(psi)
% rows = unit rail directions, tilted by psi [deg] from the diagonal
n = ones(1,3)/sqrt(3); I = eye(3); D = zeros(3);
for i = 1:3
    m = I(i,:) - (I(i,:)*n')*n; m = m/norm(m);
    D(i,:) = cosd(psi)*n + sind(psi)*m;
end
end

function rho = ikPsi(p, D, L)
% slider positions along rails d_i:  || p - rho_i d_i || = L
pd = D*p(:); disc = pd.^2 - p(:)'*p(:) + L^2;
if any(disc <= 0), rho = nan(3,1); else, rho = pd - sqrt(disc); end
end

function R = evalPsi(psi, L, s, S, M, n)
D = rails(psi);
g = linspace(-S.a, S.a, n) + s;
[X, Y, Z] = ndgrid(g, g, g); P = [X(:) Y(:) Z(:)];
R.ok = false; R.kap = inf; R.dmax = inf; R.size = inf; R.vol = inf; R.stroke = inf;
kmax = 0; dmax = 0; rmin = inf(3,1); rmax = -inf(3,1);
for k = 1:size(P,1)
    p = P(k,:);
    rho = ikPsi(p, D, L);
    if any(isnan(rho)), return; end                 % unreachable
    U = (repmat(p,3,1) - rho.*D) / L;               % unit leg vectors (rows)
    ue = sum(U.*D, 2);                              % cos(leg, rail)
    if min(ue) < S.cosMin, return; end              % too close to serial singularity
    kmax = max(kmax, cond(U ./ ue));
    cl = L/(2*M.E*M.Ab) + ue.^2/M.ka + (1 - ue.^2)/M.kg + 1/M.kj;
    K = U' * diag(1./cl) * U;
    dmax = max(dmax, S.Fmag / min(eig((K + K')/2)));
    rmin = min(rmin, rho); rmax = max(rmax, rho);
end
corners = [g([1 1 1 1 end end end end])', g([1 1 end end 1 1 end end])', ...
           g([1 end 1 end 1 end 1 end])'];
pts = [corners; rmin.*D; rmax.*D];
ext = max(pts) - min(pts);
R.kap = kmax; R.dmax = dmax; R.size = max(ext); R.vol = prod(ext);
R.stroke = max(rmax - rmin);
lo = (s - S.a - S.cl)*[1 1 1]; hi = (s + S.a + S.cl)*[1 1 1];
hit = false;
for i = 1:3, hit = hit || segHitsBox(rmin(i)*D(i,:), rmax(i)*D(i,:), lo, hi); end
R.ok = kmax <= S.kapMax && dmax <= S.dMax && ~hit;
end

function hit = segHitsBox(p0, p1, lo, hi)
% slab test: does segment p0-p1 intersect the axis-aligned box [lo, hi]?
d = p1 - p0; t0 = 0; t1 = 1; hit = false;
for k = 1:3
    if abs(d(k)) < 1e-12
        if p0(k) < lo(k) || p0(k) > hi(k), return; end
    else
        ta = (lo(k) - p0(k))/d(k); tb = (hi(k) - p0(k))/d(k);
        t0 = max(t0, min(ta, tb)); t1 = min(t1, max(ta, tb));
        if t0 > t1, return; end
    end
end
hit = true;
end

function drawPsiRobot(ax, psi, L, s, a)
hold(ax, 'on'); grid(ax, 'on');
D = rails(psi); c = s*[1 1 1]; cols = lines(3);
g = linspace(-a, a, 9) + s; [X,Y,Z] = ndgrid(g,g,g); P = [X(:) Y(:) Z(:)];
rmin = inf(3,1); rmax = -inf(3,1);
for k = 1:size(P,1)
    rho = ikPsi(P(k,:), D, L); rmin = min(rmin, rho); rmax = max(rmax, rho);
end
V = c + a*[-1 -1 -1; 1 -1 -1; 1 1 -1; -1 1 -1; -1 -1 1; 1 -1 1; 1 1 1; -1 1 1];
Ed = [1 2;2 3;3 4;4 1;5 6;6 7;7 8;8 5;1 5;2 6;3 7;4 8];
for k = 1:12, q = V(Ed(k,:),:); plot3(ax, q(:,1), q(:,2), q(:,3), 'k--'); end
rho = ikPsi(c, D, L);
for i = 1:3
    rail = [rmin(i)*D(i,:); rmax(i)*D(i,:)];
    plot3(ax, rail(:,1), rail(:,2), rail(:,3), '-', 'Color', [.6 .6 .6], 'LineWidth', 7);
    B = rho(i)*D(i,:);
    plot3(ax, [B(1) c(1)], [B(2) c(2)], [B(3) c(3)], '-', 'Color', cols(i,:), 'LineWidth', 3);
    plot3(ax, B(1), B(2), B(3), 's', 'MarkerSize', 11, 'MarkerFaceColor', cols(i,:), ...
          'MarkerEdgeColor', 'k');
end
plot3(ax, c(1), c(2), c(3), 'ko', 'MarkerSize', 10, 'MarkerFaceColor', 'y');
axis(ax, 'equal'); lim = [-1.00 0.40]; xlim(ax, lim); ylim(ax, lim); zlim(ax, lim);
view(ax, 135, 25); xlabel(ax, 'x [m]'); ylabel(ax, 'y [m]'); zlabel(ax, 'z [m]');
end
