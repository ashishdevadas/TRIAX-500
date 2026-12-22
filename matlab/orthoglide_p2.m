%% DESRO Project 2 - Orthoglide-type 3-DOF translational parallel manipulator
%  Design optimisation: smallest machine meeting
%    (1) 500 x 500 x 500 mm cubic regular workspace
%    (2) inverse condition number of kinematic Jacobian > 0.1  (kappa < 10)
%    (3) compact (minimise overall size)
%    (4) |F| = 10 N in ANY direction -> point displacement < 0.1 mm
%  Base MATLAB only (no toolboxes). Runtime: ~3-6 min for the search.
%
%  Geometry: actuated prismatic joint i slides along axis e_i (x, y, z).
%  Slider position B_i = rho_i*e_i. Parallelogram leg of length L joins
%  B_i to the platform point P (constant attachment offsets dropped: they do
%  not change the kinematics of a translational platform).
%  Constraint:  || P - rho_i*e_i || = L
%  Home pose P = 0 -> rho_i = -L, legs mutually orthogonal -> kappa = 1.

clear; clc; close all;

%% 1. Specifications
S.a      = 0.250;   % half side of cubic workspace [m]
S.kapMax = 10;      % kappa < 10  <=>  inverse condition number > 0.1
S.Fmag   = 10;      % applied force [N]
S.dMax   = 0.1e-3;  % allowed point displacement [m]
S.cosMin = 0.25;    % min cos(leg, rail): margin from serial singularity
S.cl     = 0.05;    % rail ends must stay this far outside the workspace cube [m]
S.nGrid  = 11;      % grid pts per axis during search (11 -> clean maps)
S.nFine  = 21;      % grid pts per axis for final verification

%% 2. Stiffness model parameters  (REPLACE with catalogue values)
M.E  = 2.1e11;                    % steel bars [Pa]
M.Do = 0.020;  M.Di = 0.016;      % parallelogram bar tube OD / ID [m]
M.Ab = pi/4*(M.Do^2 - M.Di^2);    % one bar cross-section [m^2]
M.ka = 5e7;    % actuator axial stiffness: ball screw + nut + bearings [N/m]
M.kg = 5e8;    % linear guide transverse stiffness [N/m]
M.kj = 2e7;    % leg joints, lumped, along the leg [N/m]

%% 3. Design space
Lv = 0.36:0.01:1.00;   % leg length L [m]
sv = -0.30:0.02:0.30;  % workspace centre = s*(1,1,1) w.r.t. isotropic pose [m]

%% 4. Grid search
nL = numel(Lv); ns = numel(sv);
KAP = inf(nL,ns); DM = inf(nL,ns); SZ = inf(nL,ns); OK = false(nL,ns);
fprintf('Searching %d designs...\n', nL*ns); tic
for i = 1:nL
    for j = 1:ns
        R = evalDesign(Lv(i), sv(j), S, M, S.nGrid);
        KAP(i,j) = R.kap; DM(i,j) = R.dmax; SZ(i,j) = R.size; OK(i,j) = R.ok;
    end
end
fprintf('Search done in %.1f s, %d feasible designs\n', toc, nnz(OK));
if ~any(OK(:))
    error('No feasible design. Relax specs, widen Lv/sv, or stiffen M.');
end
SZm = SZ; SZm(~OK) = inf;
[~, idx] = min(SZm(:)); [ib, jb] = ind2sub(size(SZm), idx);
Lsrch = Lv(ib); ssrch = sv(jb);
fprintf('Search optimum: L = %.0f mm, s = %.0f mm\n', Lsrch*1e3, ssrch*1e3);
% FINAL DESIGN (collision-free rails): L = 670 mm, s = 20 mm
Lopt = 0.67; sopt = 0.02;

%% 5. Fine verification of the optimum
Rf = evalDesign(Lopt, sopt, S, M, S.nFine);
if ~Rf.ok
    warning('Optimum fails on fine grid: pick next design / refine search.');
end

T = table(Lopt*1e3, sopt*1e3, Rf.size*1e3, Rf.stroke*1e3, Rf.kap, 1/Rf.kap, ...
          Rf.dmax*1e3, Rf.cmin, ...
    'VariableNames', {'L_mm','offset_mm','size_mm','stroke_mm', ...
                      'kappa_max','invcond_min','defl_max_mm','cos_min'});
disp(T); writetable(T, 'p2_design.csv');
fprintf('Rail travel [mm]  x: %.1f..%.1f  y: %.1f..%.1f  z: %.1f..%.1f\n', ...
        1e3*Rf.rhoLim');
fprintf('Workspace cube: centre (%.1f, %.1f, %.1f) mm, side %.0f mm\n', ...
        1e3*sopt*[1 1 1], 2e3*S.a);
fprintf('Rail end at %.0f mm, cube face at %.0f mm (clearance %.0f mm)\n', ...
        1e3*Rf.railEnd, 1e3*(sopt - S.a), 1e3*((sopt - S.a) - Rf.railEnd));

%% 6. Figure 1 - design-space map
f1 = figure('Name','Design space','Color','w');
imagesc(sv*1e3, Lv*1e3, min(log10(KAP), 3)); axis xy; hold on
contour(sv*1e3, Lv*1e3, double(OK), [0.5 0.5], 'w', 'LineWidth', 2);
plot(ssrch*1e3, Lsrch*1e3, 'rp', 'MarkerSize', 16, 'MarkerFaceColor', 'r');
plot(sopt*1e3, Lopt*1e3, 'wo', 'MarkerSize', 10, 'LineWidth', 2);
cb = colorbar; cb.Label.String = 'log_{10}(\kappa_{max}) over workspace';
xlabel('Workspace offset s [mm]'); ylabel('Leg length L [mm]');
title('Max \kappa (white: feasible incl. rail clearance, star: optimum, circle: selected)');
exportgraphics(f1, 'fig1_design_space.png', 'Resolution', 200);

%% 7. Figure 2 - kappa and deflection maps inside the workspace
n = S.nFine; g = linspace(-S.a, S.a, n) + sopt; mid = ceil(n/2);
Kap = permute(reshape(Rf.kapAll, n, n, n), [2 1 3]);       % meshgrid order
Def = permute(reshape(Rf.dAll*1e3, n, n, n), [2 1 3]);
gm = g*1e3;
f2 = figure('Name','Workspace maps','Color','w','Position',[100 100 1200 500]);
subplot(1,2,1);
slice(gm, gm, gm, Kap, gm([1 end]), gm(end), gm([1 mid]));
shading interp; colorbar; axis equal tight; view(135, 25);
xlabel('x [mm]'); ylabel('y [mm]'); zlabel('z [mm]');
title(sprintf('\\kappa (max %.2f, limit %g)', Rf.kap, S.kapMax));
subplot(1,2,2);
slice(gm, gm, gm, Def, gm([1 end]), gm(end), gm([1 mid]));
shading interp; colorbar; axis equal tight; view(135, 25);
xlabel('x [mm]'); ylabel('y [mm]'); zlabel('z [mm]');
title(sprintf('Worst-case deflection @10 N [mm] (max %.4f, limit 0.1)', Rf.dmax*1e3));
exportgraphics(f2, 'fig2_workspace_maps.png', 'Resolution', 200);

%% 8. Figure 3 + animation - robot tracing the workspace cube edges
a = S.a; c = sopt*[1 1 1];
Vtx = c + a*[-1 -1 -1; 1 -1 -1; 1 1 -1; -1 1 -1; -1 -1 -1; ...
             -1 -1  1; 1 -1  1; 1 1  1; -1 1  1; -1 -1  1];
nSeg = 30; path = [];
for k = 1:size(Vtx,1)-1
    t = linspace(0, 1, nSeg)'; t(end) = [];
    s5 = 10*t.^3 - 15*t.^4 + 6*t.^5;            % 5th-order motion law
    path = [path; Vtx(k,:) + s5.*(Vtx(k+1,:) - Vtx(k,:))]; %#ok<AGROW>
end
path = [path; Vtx(end,:)];

f3 = figure('Name','Orthoglide animation','Color','w','Position',[100 100 800 700]);
ax = axes(f3);
lim = [min(Rf.rhoLim(:)) - 0.05, c(1) + a + 0.15];
try
    vw = VideoWriter('p2_animation.mp4', 'MPEG-4');
catch
    vw = VideoWriter('p2_animation.avi', 'Motion JPEG AVI');
end
vw.FrameRate = 30; open(vw);
for k = 1:size(path,1)
    drawRobot(ax, path(k,:), Lopt, Rf.rhoLim, c, a, lim);
    title(ax, sprintf('Orthoglide-type PM  L = %.0f mm   P = (%.0f, %.0f, %.0f) mm', ...
          Lopt*1e3, 1e3*path(k,:)));
    drawnow; writeVideo(vw, getframe(f3));
end
close(vw);
drawRobot(ax, c, Lopt, Rf.rhoLim, c, a, lim);
title(ax, 'Orthoglide-type PM at workspace centre');
exportgraphics(f3, 'fig3_robot.png', 'Resolution', 200);
fprintf('Saved: p2_design.csv, fig1..3 PNGs, animation video\n');

%% ===================== Local functions =====================

function rho = ikOrtho(p, L)
% Inverse geometric model: platform position p (1x3) -> rail positions rho
r2 = L^2 - (sum(p.^2) - p.^2);
if any(r2 <= 0), rho = nan(1,3); else, rho = p - sqrt(r2); end
end

function R = evalDesign(L, s, S, M, n)
% Evaluate one design (L, s) on an n^3 grid of the cubic workspace.
g = linspace(-S.a, S.a, n);
[X, Y, Z] = ndgrid(g, g, g);
P = [X(:) Y(:) Z(:)] + s;
N = size(P, 1);
R.ok = false; R.kap = inf; R.dmax = inf; R.cmin = 0; R.size = inf;
R.stroke = inf; R.rhoLim = nan(3,2); R.railEnd = inf;
R.kapAll = nan(N,1); R.dAll = nan(N,1); R.cAll = nan(N,1);
rhoAll = nan(N,3);
for k = 1:N
    p = P(k,:);
    rho = ikOrtho(p, L);
    if any(isnan(rho)), return; end              % point not reachable
    U  = (repmat(p, 3, 1) - diag(rho)) / L;      % row i = unit leg vector u_i
    ue = diag(U);                                % u_i . e_i  (> 0)
    % Kinematics:  U * p_dot = diag(ue) * rho_dot  ->  rho_dot = Jinv * p_dot
    Jinv = U ./ ue;
    R.kapAll(k) = cond(Jinv);
    % Stiffness: each leg = springs in series along u_i
    %   bars (2 in parallel) + actuator (projected) + guide (projected) + joints
    cl = L/(2*M.E*M.Ab) + ue.^2/M.ka + (1 - ue.^2)/M.kg + 1/M.kj;
    K  = U' * diag(1./cl) * U;                   % Cartesian stiffness [N/m]
    R.dAll(k) = S.Fmag / min(eig((K + K')/2));   % worst direction
    R.cAll(k) = min(ue);
    rhoAll(k,:) = rho;
end
R.kap  = max(R.kapAll);
R.dmax = max(R.dAll);
R.cmin = min(R.cAll);
R.rhoLim = [min(rhoAll)' max(rhoAll)'];
R.stroke = max(R.rhoLim(:,2) - R.rhoLim(:,1));
R.size = max(max(P) - min(rhoAll));            % rail start -> far workspace face
R.railEnd = max(rhoAll(:));                      % closest rail end to the workspace
R.ok = R.kap <= S.kapMax && R.dmax <= S.dMax && R.cmin >= S.cosMin && ...
       R.railEnd <= (s - S.a) - S.cl;            % rails must not enter the cube
end

function drawRobot(ax, p, L, rhoLim, c, a, lim)
% Rails offset by b_i and legs attached at P + b_i (same offset):
% constant offsets do not change the kinematics of a translational platform,
% but they remove the rail/leg collision of the "all on the axes" sketch.
cla(ax); hold(ax, 'on'); grid(ax, 'on');
E = eye(3); cols = lines(3); w = 0.03;            % parallelogram half-width
off = 0.09;                                      % rail offset [m]
b = off*[E(2,:); E(3,:); E(1,:)];                % b_i perpendicular to e_i
rho = ikOrtho(p, L);
drawCube(ax, c, a);
Cpts = p + b;                                    % platform attachment points
fill3(ax, Cpts(:,1), Cpts(:,2), Cpts(:,3), [1 0.85 0.2], 'FaceAlpha', 0.8);
for i = 1:3
    e = E(i,:);
    rail = b(i,:) + [rhoLim(i,1)*e; rhoLim(i,2)*e];
    plot3(ax, rail(:,1), rail(:,2), rail(:,3), '-', 'Color', [.6 .6 .6], 'LineWidth', 7);
    B = b(i,:) + rho(i)*e;
    nv = E(mod(i+1,3)+1,:)*w;                    % parallelogram width direction
    for sgn = [-1 1]
        q = [B + sgn*nv; Cpts(i,:) + sgn*nv];
        plot3(ax, q(:,1), q(:,2), q(:,3), '-', 'Color', cols(i,:), 'LineWidth', 2.5);
    end
    plot3(ax, B(1), B(2), B(3), 's', 'MarkerSize', 12, ...
          'MarkerFaceColor', cols(i,:), 'MarkerEdgeColor', 'k');
end
plot3(ax, p(1), p(2), p(3), 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k');
axis(ax, 'equal'); xlim(ax, lim); ylim(ax, lim); zlim(ax, lim);
view(ax, 135, 25); xlabel(ax, 'x [m]'); ylabel(ax, 'y [m]'); zlabel(ax, 'z [m]');
end

function drawCube(ax, c, a)
V = c + a*[-1 -1 -1; 1 -1 -1; 1 1 -1; -1 1 -1; -1 -1 1; 1 -1 1; 1 1 1; -1 1 1];
Ed = [1 2;2 3;3 4;4 1;5 6;6 7;7 8;8 5;1 5;2 6;3 7;4 8];
for k = 1:size(Ed,1)
    q = V(Ed(k,:),:);
    plot3(ax, q(:,1), q(:,2), q(:,3), 'k--', 'LineWidth', 0.8);
end
end
