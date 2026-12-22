%% DESRO P2 - Module 3: Stiffness model with leg bending (Virtual Joint Method)
%  Innovation 2. Each leg  P-R-Pa-R  is modelled as a serial chain of 6-DOF
%  elastic elements + passive joints (Pashkevich-type VJM):
%    actuator + linear guide (at slider B_i)
%    revolute joint R1 bearing (at B_i)   - free about a_i (passive)
%    parallelogram: 2 tube bars as beams, pinned in-plane (passive translation v_i)
%    revolute joint R2 bearing (at C_i)   - free about a_i (passive)
%  Leg stiffness:  K_i = top-left 6x6 of  [C_i  Jq; Jq'  0]^-1
%  Platform:       K = sum K_i ,  deflection = C_tt * F  (C = K^-1)
%  Validation: with bending + rotations rigid, it must equal the axial model.
%  Twist t = [v; w], wrench = [f; m]. Base MATLAB only. Runtime < 1 min.

clear; clc; close all;

%% 1. Design and stiffness parameters  (REPLACE with catalogue values)
L = 0.67; s = 0.02; a = 0.25; Fmag = 10; dMax = 0.1e-3;
M.E   = 2.1e11;  M.G = 8.1e10;       % steel [Pa]
M.Do  = 0.020;   M.Di = 0.016;       % bar tube OD / ID [m]
M.w   = 0.040;   % half-spacing of the 2 parallelogram bars [m]
M.off = 0.090;   % rail / attachment offset [m] (kinematics unchanged)
M.ka  = 5e7;     % actuator axial (ball screw + nut + bearings) [N/m]
M.kg  = 5e8;     % linear guide transverse [N/m]
M.kgr = 2e5;     % linear guide carriage tilt [N.m/rad]
M.kjt = 4e7;     % revolute joint bearing, translational [N/m]
M.kjr = 1e5;     % revolute joint bearing, tilt (axes perp. to joint axis) [N.m/rad]
M.bend = 1;      % 1 = real bars; 1e9 = rigid in bending/torsion (validation)
M.kroll = M.kgr; % guide roll stiffness (about the rail axis) [N.m/rad]
M.le = 0; M.ln = 0;  % guide (carriage centre) position w.r.t. joint: along rail / below joint [m]
M.kbr = 1e15;    % slider bracket stiffness, transverse to the rail [N/m] (rigid = no bracket)
M.kbe = 1e15;    % slider bracket stiffness along the rail [N/m]

% FINAL HARDWARE (sizing + CAD): tubes 25x2 @120 mm, ball screw d20 lead 20 fixed-fixed,
% TWO size-20 rails per axis 120 mm apart (4 carriages), joint on a 220 mm bracket,
% 7204 angular-contact pair @70 mm spread
Mrec = M; Mrec.Do = 0.025; Mrec.Di = 0.021; Mrec.w = 0.060;
Mrec.ka = 1.03e8; Mrec.kjr = 2.45e5;
Mrec.kg = 1e9; Mrec.kgr = 4e6; Mrec.kroll = 5.8e6;     % twin-rail guide
Mrec.le = -0.145; Mrec.ln = -0.283;                     % carriage centre 283 mm below joint
Mrec.kbr = 3.25e7; Mrec.kbe = 4.82e7;                   % hollow aluminium bracket (30 mm plate, 10 mm walls), solid FEA (sim/bracket_modal_al.py)
% Same bracket on ONE rail (narrow carriage: low roll stiffness, catalogue-dependent)
Mone = Mrec; Mone.kg = 5e8; Mone.kgr = 2e6; Mone.kroll = 2e4;

%% 2. Workspace grid
nW = 9; g = linspace(-a, a, nW) + s;
[X, Y, Z] = ndgrid(g, g, g); P = [X(:) Y(:) Z(:)]; nP = size(P,1);

%% PART A - Validation against the axial model of orthoglide_p2.m
Mrig = M; Mrig.bend = 1e9; Mrig.kgr = 1e15; Mrig.kjr = 1e15;
pts = [s s s; (s-a)*[1 1 1]; (s+a)*[1 1 1]];
fprintf('PART A - validation (bending & rotations rigid -> must equal axial model)\n');
for k = 1:3
    p = pts(k,:)';
    fprintf('  P = (%4.0f,%4.0f,%4.0f) mm : axial %.6f mm | VJM-rigid %.6f mm\n', ...
            1e3*p, 1e3*axialDefl(p, L, Fmag), 1e3*deflVJM(p, L, Mrig, Fmag));
end

%% PART B - Full model over the workspace: baseline vs recommended
dAx = zeros(nP,1); dB = zeros(nP,1); dR = zeros(nP,1); rB = zeros(nP,1); d1 = zeros(nP,1);
for k = 1:nP
    p = P(k,:)';
    dAx(k) = axialDefl(p, L, Fmag);
    [dB(k), rB(k)] = deflVJM(p, L, M, Fmag);
    dR(k) = deflVJM(p, L, Mrec, Fmag);
    d1(k) = deflVJM(p, L, Mone, Fmag);
end
[~, iw] = max(dB); pw = P(iw,:)';
TB = table({'Axial model (module 1)';'VJM baseline';'VJM final: bracket + ONE rail';'VJM final: bracket + TWO rails'}, ...
           1e3*[max(dAx); max(dB); max(d1); max(dR)], ...
           [max(dAx); max(dB); max(d1); max(dR)] <= dMax, ...
    'VariableNames', {'Model','max_defl_mm','meets_0p1mm'});
fprintf('\nPART B - worst-case deflection @ %g N over the workspace\n', Fmag); disp(TB);
fprintf('Worst point (baseline): (%.0f, %.0f, %.0f) mm, platform rotation %.2e rad\n', ...
        1e3*pw, rB(iw));
writetable(TB, 'p2_stiffness_summary.csv');

%% PART C - Contribution of each compliance source at the worst point
base = deflVJM(pw, L, M, Fmag);
names = {'Joint tilt','Joint transl.','Bar bending','Guide tilt','Actuator','Guide transl.'};
mods  = {struct('kjr',1e15), struct('kjt',1e15), struct('bend',1e9), ...
         struct('kgr',1e15), struct('ka',1e15),  struct('kg',1e15)};
drop = zeros(1, numel(names));
for c = 1:numel(names)
    Mc = M; f = fieldnames(mods{c});
    Mc.(f{1}) = mods{c}.(f{1});
    if strcmp(f{1}, 'kgr'), Mc.kroll = Mc.kgr; end      % guide tilt = all 3 rotations
    drop(c) = 100*(1 - deflVJM(pw, L, Mc, Fmag)/base);
end
TC = table(names', drop', 'VariableNames', {'Source_made_rigid','defl_reduction_pct'});
fprintf('\nPART C - share of each source at the worst point\n'); disp(TC);

%% PART D - Design fixes (worst over a 7^3 grid)
g7 = linspace(-a, a, 7) + s; [X7,Y7,Z7] = ndgrid(g7,g7,g7); P7 = [X7(:) Y7(:) Z7(:)];
cases = [ 20 16 40 1e5 2e5;   % baseline
          25 21 40 1e5 2e5;   % thicker tubes
          30 26 40 1e5 2e5;
          20 16 60 1e5 2e5;   % wider bar spacing
          20 16 40 3e5 2e5;   % stiffer joint bearings
          20 16 40 1e5 6e5;   % stiffer guide carriages
          25 21 50 2e5 4e5];  % recommended combination
lab = {'Baseline','Tube 25','Tube 30','Spacing 60','Joint 3e5','Guide 6e5','Recommended'};
dD = zeros(size(cases,1),1); mass = zeros(size(cases,1),1);
for c = 1:size(cases,1)
    Mc = M; Mc.Do = cases(c,1)/1e3; Mc.Di = cases(c,2)/1e3; Mc.w = cases(c,3)/1e3;
    Mc.kjr = cases(c,4); Mc.kgr = cases(c,5); Mc.kroll = Mc.kgr;
    dmax = 0;
    for k = 1:size(P7,1), dmax = max(dmax, deflVJM(P7(k,:)', L, Mc, Fmag)); end
    dD(c) = dmax;
    mass(c) = 2*pi/4*(Mc.Do^2 - Mc.Di^2)*L*7850;     % one leg, two bars [kg]
end
TD = table(lab', cases(:,1), cases(:,2), cases(:,3), cases(:,4), cases(:,5), ...
           1e3*dD, mass, dD <= dMax, ...
    'VariableNames', {'Case','Do_mm','Di_mm','w_mm','kjr_Nm_rad','kgr_Nm_rad', ...
                      'max_defl_mm','bar_mass_kg','meets_spec'});
fprintf('\nPART D - design fixes\n'); disp(TD); writetable(TD, 'p2_stiffness_fixes.csv');

%% Figures
fC = figure('Name','Stiffness VJM','Color','w','Position',[100 100 1200 480]);
subplot(1,2,1);
bar(categorical(names, names), drop); grid on
ylabel('Deflection reduction if made rigid [%]');
title(sprintf('Compliance sources at worst point (\\delta = %.3f mm)', 1e3*base));
subplot(1,2,2);
b = bar(categorical(lab, lab), 1e3*dD); b.FaceColor = 'flat';
b.CData(dD >  dMax, :) = repmat([0.85 0.33 0.10], nnz(dD >  dMax), 1);
b.CData(dD <= dMax, :) = repmat([0.00 0.45 0.74], nnz(dD <= dMax), 1);
yline(1e3*dMax, 'r--', '0.1 mm spec', 'LineWidth', 1.5); grid on
ylabel('Worst-case deflection @10 N [mm]');
title('Design fixes (orange = fails, blue = passes)');
exportgraphics(fC, 'figC_stiffness.png', 'Resolution', 200);

fM = figure('Name','Deflection map','Color','w','Position',[100 100 1200 480]);
for sp = 1:2
    subplot(1,2,sp);
    if sp == 1, d = dB*1e3; ttl = 'Baseline'; else, d = dR*1e3; ttl = 'Final (twin rails)'; end
    scatter3(P(:,1)*1e3, P(:,2)*1e3, P(:,3)*1e3, 15 + 200*d/max(dB*1e3), d, 'filled', ...
             'MarkerFaceAlpha', 0.6); hold on
    [dm, im] = max(d);
    plot3(P(im,1)*1e3, P(im,2)*1e3, P(im,3)*1e3, 'rp', 'MarkerSize', 22, 'MarkerFaceColor', 'r');
    clim([0 max(dB)*1e3]); cb = colorbar; cb.Label.String = '\delta_{max} @10 N [mm]';
    axis equal tight; grid on; view(-45, 20);
    xlabel('x [mm]'); ylabel('y [mm]'); zlabel('z [mm]');
    title(sprintf('%s: max %.3f mm', ttl, dm));
end
exportgraphics(fM, 'figD_deflection_map.png', 'Resolution', 200);
fprintf('\nSaved: p2_stiffness_summary.csv, p2_stiffness_fixes.csv, figC_stiffness.png, figD_deflection_map.png\n');

%% ===================== Local functions =====================

function rho = ikOrtho(p, L)
p = p(:)'; r2 = L^2 - (sum(p.^2) - p.^2);
if any(r2 <= 0), rho = nan(1,3); else, rho = p - sqrt(r2); end
end

function d = axialDefl(p, L, F)
% Module-1 axial model (same parameters as orthoglide_p2.m)
E = 2.1e11; Ab = pi/4*(0.020^2 - 0.016^2); ka = 5e7; kg = 5e8; kj = 2e7;
rho = ikOrtho(p, L); pr = p(:)';
U = (repmat(pr,3,1) - diag(rho)) / L; ue = diag(U);
cl = L/(2*E*Ab) + ue.^2/ka + (1 - ue.^2)/kg + 1/kj;
K = U' * diag(1./cl) * U;
d = F / min(eig((K + K')/2));
end

function S = skw(v)
S = [0 -v(3) v(2); v(3) 0 -v(1); -v(2) v(1) 0];
end

function T = Tm(A, Pt)
% twist [v; w] expressed at point A  ->  same twist expressed at point Pt
T = eye(6); T(1:3,4:6) = -skw(Pt - A);
end

function R = frame(x, yhint)
x = x/norm(x); y = yhint - (yhint'*x)*x; y = y/norm(y); z = cross(x, y);
R = [x y z];
end

function K = beamK(L, E, G, A, I, J, bend)
% End stiffness of a clamped-start tube bar, local x along the bar,
% twist order [ux uy uz rx ry rz]. In-plane (uy, rz) released: pinned bars.
K = zeros(6);
K(1,1) = E*A/L;
K(4,4) = bend*G*J/L;
EI = bend*E*I;
Cz = [L^3/(3*EI), -L^2/(2*EI); -L^2/(2*EI), L/EI];
K([3 5],[3 5]) = inv(Cz);
end

function Kl = legK(p, i, L, M)
Ey = eye(3);
e = Ey(:,i); a = Ey(:,mod(i+1,3)+1); b = M.off*Ey(:,mod(i,3)+1);
rho = ikOrtho(p, L); B = b + rho(i)*e; C = p + b; u = (C - B)/L;
Cl = zeros(6);
% actuator (ball screw) along the rail at the joint line
R = frame(e, a);
Cl = Cl + addEl(B, R, diag([1/M.ka 0 0 0 0 0]), p);
% linear guide at the carriage centre (lever arm to the joint)
nh = Ey(:,mod(i,3)+1); Bg = B + M.le*e + M.ln*nh;
Cl = Cl + addEl(Bg, R, diag([0 1/M.kg 1/M.kg 1/M.kroll 1/M.kgr 1/M.kgr]), p);
% slider bracket bending (transverse) at the joint
Cl = Cl + addEl(B, R, diag([1/M.kbe 1/M.kbr 1/M.kbr 0 0 0]), p);
% joint bearings R1 (at B) and R2 (at C): rotation about a_i is passive
Ra = frame(a, u);
cj = diag([1/M.kjt 1/M.kjt 1/M.kjt 0 1/M.kjr 1/M.kjr]);
Cl = Cl + addEl(B, Ra, cj, p) + addEl(C, Ra, cj, p);
% parallelogram: local x = u, y = in-plane (towards a), z = normal
Rp = frame(u, a);
Ab = pi/4*(M.Do^2 - M.Di^2); Ib = pi/64*(M.Do^4 - M.Di^4); Jb = 2*Ib;
Kb = beamK(L, M.E, M.G, Ab, Ib, Jb, M.bend);
Kp = zeros(6);
for sgn = [-1 1]
    Ti = inv(Tm([0; sgn*M.w; 0], [0;0;0]));
    Kp = Kp + Ti'*Kb*Ti;
end
idx = [1 3 4 5 6];                          % uy = passive parallelogram motion
Cp = zeros(6); Cp(idx,idx) = inv(Kp(idx,idx));
Cl = Cl + addEl(C, Rp, Cp, p);
% passive joint twists at platform point p
v = Rp(:,2);
Jq = [[cross(a, p - B); a], [v; zeros(3,1)], [cross(a, p - C); a]];
Mi = [Cl Jq; Jq' zeros(3)] \ eye(9);
Kl = Mi(1:6,1:6);
end

function Cg = addEl(A, R, c, p)
Rb = blkdiag(R, R); T = Tm(A, p);
Cg = T * (Rb*c*Rb') * T';
end

function [d, rot] = deflVJM(p, L, M, F)
p = p(:); K = zeros(6);
for i = 1:3, K = K + legK(p, i, L, M); end
C = K \ eye(6); Ctt = (C(1:3,1:3) + C(1:3,1:3)')/2;
[V, D] = eig(Ctt); [lam, ix] = max(diag(D));
d = F*lam;
t = C*[F*V(:,ix); 0; 0; 0]; rot = norm(t(4:6));
end
