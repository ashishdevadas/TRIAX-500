"""TRIAX-500 extra analyses: motor torque/speed vs servo limits, stiffness ellipsoids, modal analysis."""
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from sim_core import *
rng = np.random.default_rng(1)
d = np.load('sim_data.npz'); t = d['t']; Tt = d['T']; Nt = d['N']
plt.rcParams.update({'font.size': 10})
out = {}

# ------------------------------------------------------------ 1. motor: worst case over workspace
g = np.linspace(-A, A, 7) + S; Tw, Nw = [], []
for x in g:
    for y in g:
        for z in g:
            p = np.array([x, y, z])
            Ji = jac(p)[2]; Vj = np.linalg.svd(Ji)[2]; Vf = np.linalg.svd(np.linalg.inv(Ji.T))[2]
            dirs = [sg * v for v in np.r_[Vj, Vf] for sg in (1, -1)]           # exact worst-case directions
            dirs += [sg * e for e in I3 for sg in (1, -1)] + [q / np.linalg.norm(q) for q in rng.normal(size=(12, 3))]
            for dv in dirs:
                for da in dirs:
                    _, _, T, n = actuator(p, 0.5 * dv, 5.0 * da, F_ext=10 * da)
                    Tw.append(T); Nw.append(n)
Tw, Nw = np.abs(np.array(Tw)), np.abs(np.array(Nw))
out['T_worst'] = max(Tw.max(), np.abs(Tt).max()); out['n_worst'] = max(Nw.max(), np.abs(Nt).max()); out['T_rms_path'] = np.sqrt((Tt**2).mean(0)).max()
fig, ax = plt.subplots(1, 2, figsize=(12, 4.3), dpi=150)
for j, (c, lab) in enumerate(zip(['#1f77b4', '#2ca02c', '#d62728'], ['x motor', 'y motor', 'z motor (vertical)'])):
    ax[0].plot(t, Tt[:, j], color=c, lw=1.2, label=lab)
ax[0].axhline(SERVO['T_rated'], color='#c00000', ls='--', lw=1); ax[0].axhline(-SERVO['T_rated'], color='#c00000', ls='--', lw=1)
ax[0].text(t[-1], SERVO['T_rated'], 'rated 2.39 N·m ', color='#c00000', ha='right', va='top', fontsize=8)
ax[0].set_xlabel('time [s]'); ax[0].set_ylabel('motor torque [N·m]'); ax[0].set_ylim(-2.7, 2.7); ax[0].grid(alpha=.3)
ax[0].legend(fontsize=8, loc='upper left', ncol=3, frameon=False); ax[0].set_title('Torque along the duty path (RMS %.2f N·m max axis)' % out['T_rms_path'], loc='left')
nn = np.linspace(0, 5000, 200)
rated = np.where(nn <= 3000, SERVO['T_rated'], SERVO['T_rated'] * 3000 / np.maximum(nn, 1))
peak = np.where(nn <= 3000, SERVO['T_peak'], SERVO['T_peak'] * (1 - 0.5 * (nn - 3000) / 2000))
ax[1].fill_between(nn, 0, peak, color='#f4cccc', label='intermittent zone (typical 750 W servo)')
ax[1].fill_between(nn, 0, rated, color='#d9ead3', label='continuous zone')
ax[1].scatter(Nw.flatten(), Tw.flatten(), s=2, color='0.55', alpha=0.25, label='random worst-case moves, whole workspace')
ax[1].scatter(np.abs(Nt).flatten(), np.abs(Tt).flatten(), s=4, color='#1f4e8c', label='duty path')
ax[1].set_xlabel('motor speed [rpm]'); ax[1].set_ylabel('|torque| [N·m]'); ax[1].set_xlim(0, 5000); ax[1].set_ylim(0, 7.5)
ax[1].legend(fontsize=7.5, loc='upper right'); ax[1].grid(alpha=.3)
ax[1].set_title('Operating points vs servo limits (worst %.2f N·m, %.0f rpm)' % (out['T_worst'], out['n_worst']), loc='left')
fig.tight_layout(); fig.savefig('f12_motor.png'); plt.close(fig)

# ------------------------------------------------------------ 2. stiffness ellipsoids
fig = plt.figure(figsize=(12, 5.2), dpi=150); ax = fig.add_subplot(1, 2, 1, projection='3d')
g3 = np.array([-A, 0, A]) + S; uu, vv = np.mgrid[0:2*np.pi:24j, 0:np.pi:12j]
sph = np.stack([np.cos(uu)*np.sin(vv), np.sin(uu)*np.sin(vv), np.cos(vv)], -1)
sc = 1.0e3 * 1.3e3                                # m -> plotted mm, x1300 exaggeration
cmap = plt.get_cmap('viridis'); dmax = 0.06
from matplotlib.colors import LogNorm; nrm = LogNorm(0.002, 0.06)
for x in g3:
    for y in g3:
        for z in g3:
            p = np.array([x, y, z]); lam, Vv = np.linalg.eigh(compliance_tt(p))
            ax_len = np.maximum(lam / lam[-1] * 45.0, 6.0)                 # shape normalised: largest semi-axis 45 mm
            E_ = (sph * ax_len) @ Vv.T + p * 1e3
            ax.plot_surface(E_[..., 0], E_[..., 1], E_[..., 2], color=cmap(nrm(10 * lam[-1] * 1e3)), linewidth=0, shade=True)
c0 = S * 1e3; a0 = A * 1e3
for s1 in (-1, 1):
    for s2 in (-1, 1):
        for k in range(3):
            q = np.zeros((2, 3)) + c0; q[:, k] += [-a0, a0]; q[:, (k + 1) % 3] += s1 * a0; q[:, (k + 2) % 3] += s2 * a0
            ax.plot(*q.T, 'k--', lw=0.5)
ax.set_box_aspect((1, 1, 1)); ax.view_init(22, -135)
ax.set_xlabel('x [mm]'); ax.set_ylabel('y [mm]'); ax.set_zlabel('z [mm]')
ax.set_title('Deflection ellipsoids (shape normalised, colour = size)', loc='left')
m = plt.cm.ScalarMappable(cmap=cmap, norm=nrm); fig.colorbar(m, ax=ax, shrink=0.6, label='largest deflection [mm]')
ax2 = fig.add_subplot(1, 2, 2); tt = np.linspace(-A, A, 101) + S; ax_l = []
for tv in tt:
    ax_l.append(10 * np.linalg.eigvalsh(compliance_tt(np.array([tv] * 3))) * 1e3)
ax_l = np.array(ax_l)
for j, lab in enumerate(['smallest', 'middle', 'largest']):
    ax2.plot(tt * 1e3, ax_l[:, j], lw=1.6, label=lab + ' axis')
ax2.axhline(0.1, color='#c00000', ls='--', lw=1); ax2.text(tt[-1] * 1e3, 0.1, 'limit 0.1 mm ', color='#c00000', ha='right', va='top', fontsize=8)
ax2.set_xlabel('position on the diagonal p = (t, t, t) [mm]'); ax2.set_ylabel('deflection under 10 N [mm]')
ax2.set_title('Ellipsoid axes along the workspace diagonal', loc='left'); ax2.grid(alpha=.3); ax2.legend(fontsize=8, frameon=False)
ax2.set_ylim(0, 0.11)
fig.tight_layout(); fig.savefig('f13_ellipsoids.png'); plt.close(fig)
lam_c = 10 * np.linalg.eigvalsh(compliance_tt(np.array([S] * 3))) * 1e3
lam_w = 10 * np.linalg.eigvalsh(compliance_tt(np.array([S - A] * 3))) * 1e3
out['ell_centre'] = lam_c; out['ell_worst'] = lam_w

# ------------------------------------------------------------ 3. modal analysis (lumped platform + local modes)
def plat_modes(p):
    Kt = np.linalg.inv(compliance_tt(p)); return np.sqrt(np.linalg.eigvalsh(Kt) / m_eff) / (2 * np.pi)
g9 = np.linspace(-A, A, 9) + S
F1 = np.array([[[plat_modes(np.array([x, y, z]))[0] for z in g9] for y in g9] for x in g9])
f_path = np.array([plat_modes(p) for p in d['P']])
I_b = np.pi / 64 * (0.025**4 - 0.021**4); mu = 7850 * Ab_bar
f_tube = np.pi / (2 * L**2) * np.sqrt(2.1e11 * I_b / mu)          # pinned-pinned first bending
f_screw = np.sqrt(M['ka'] / m_sl) / (2 * np.pi)
out.update(f1_min=F1.min(), f1_max=F1.max(), f_tube=f_tube, f_screw=f_screw)
br = np.load('bracket_modal_al.npz') if __import__('os').path.exists('bracket_modal_al.npz') else None
fig, ax = plt.subplots(1, 2, figsize=(12, 4.2), dpi=150)
for j, lab in enumerate(['1st', '2nd', '3rd']):
    ax[0].plot(t, f_path[:, j], lw=1.4, label=lab + ' platform mode')
ax[0].set_xlabel('time along duty path [s]'); ax[0].set_ylabel('frequency [Hz]'); ax[0].grid(alpha=.3); ax[0].legend(fontsize=8, frameon=False)
ax[0].set_title('Platform modes along the path (lumped model)', loc='left'); ax[0].set_ylim(0, None)
labs = ['Platform 1st mode\n(worst point)', 'Slider on\nball screw', 'Leg tube\nbending']; vals = [F1.min(), f_screw, f_tube]
if br is not None: labs.append('Slider bracket\n(FEA, 1st)'); vals.append(br['f'][0])
b = ax[1].bar(labs, vals, color=['#1f4e8c', '#5b9bd5', '#a5a5a5', '#ed7d31'][:len(vals)])
for bb, v in zip(b, vals): ax[1].text(bb.get_x() + bb.get_width() / 2, v, '%.0f Hz' % v, ha='center', va='bottom', fontsize=9)
ax[1].set_ylabel('frequency [Hz]'); ax[1].set_title('Lowest natural frequency of each part', loc='left'); ax[1].grid(alpha=.3, axis='y')
fig.tight_layout(); fig.savefig('f14_modal.png'); plt.close(fig)
for k, v in out.items(): print(k, np.round(v, 3))
