"""TRIAX-500 duty-cycle simulation video: CAD motion (left) + live kappa, deflection, motor torque, clearance (right)."""
import numpy as np, sys, os, subprocess
sys.path.insert(0, '../cad')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection
import desro_cad as D, export_render as R, cad_views as V, zrender as Z
import sim_core as SC

d = np.load('sim_data.npz'); t, P = d['t'], d['P']
K, DF, T, CL = d['K'], d['DF'] * 1e3, d['T'], d['CL']
VIEW, UP = np.array([1, 1, 0.8]), np.array([0, 0, 1.0])
dv = VIEW / np.linalg.norm(VIEW); r = np.cross(UP, dv); r /= np.linalg.norm(r); u = np.cross(dv, r)

FT, FC = [], []
for k, sh in D.build_fixed().items():
    tr = R.mesh(sh, 1.5); FT.append(tr); FC.append(np.tile(D.color_of(k), (len(tr), 1)))
FT, FC = np.concatenate(FT), np.concatenate(FC)
xy = np.stack([FT @ r, FT @ u], -1).reshape(-1, 2); lo, hi = xy.min(0) - 80, xy.max(0) + 80
cube = V.cube_lines(r, u)
Pmm = P * 1e3; trace = np.stack([Pmm @ r, Pmm @ u], -1)

plt.rcParams.update({'font.size': 11, 'axes.titlesize': 11})
fig = plt.figure(figsize=(19.2, 10.8), dpi=100)
axC = fig.add_axes((0.01, 0.0, 0.54, 0.90))
rows = [('Condition number κ', K, 10, 'limit 10', (0, 11)),
        ('Deflection under 10 N [mm]', DF, 0.1, 'limit 0.1 mm', (0, 0.11)),
        ('Motor torque [N·m]', T, 2.39, 'servo rated 2.39 N·m', (-2.6, 2.6)),
        ('Leg/platform clearance [mm]', CL, None, '', (0, max(60, CL.max() * 1.1)))]
axs = [fig.add_axes((0.60, 0.77 - 0.225 * i, 0.37, 0.17)) for i in range(4)]
os.makedirs('vframes', exist_ok=True)
start = int(sys.argv[1]) if len(sys.argv) > 1 else 0
stop = int(sys.argv[2]) if len(sys.argv) > 2 else len(t)
for f in range(start, stop):
    mov = D.build_moving(Pmm[f]); TT, CC = [FT], [FC]
    for k, sh in mov.items():
        tr = R.mesh(sh, 2.0); TT.append(tr); CC.append(np.tile(D.color_of(k), (len(tr), 1)))
    img = Z.render(np.concatenate(TT), np.concatenate(CC), VIEW, UP, lo, hi, px_per_mm=0.9, ss=3)
    axC.clear(); axC.imshow(img, extent=(lo[0], hi[0], lo[1], hi[1]), interpolation='lanczos', zorder=1)
    axC.add_collection(LineCollection(cube, colors='k', linestyles=(0, (4, 3)), linewidths=0.6, zorder=2))
    axC.plot(*trace[:f + 1].T, color='#d62728', lw=1.6)
    axC.set_xlim(lo[0], hi[0]); axC.set_ylim(lo[1], hi[1]); axC.set_aspect('equal'); axC.axis('off')
    for ax, (ttl, y, lim, ltxt, yl) in zip(axs, rows):
        ax.clear()
        if y.ndim == 1:
            ax.plot(t, y, color='0.82', lw=1.2); ax.plot(t[:f + 1], y[:f + 1], color='#1f4e8c', lw=1.8)
            ax.plot(t[f], y[f], 'o', color='#1f4e8c', ms=5)
        else:
            for j, (c, lab) in enumerate(zip(['#1f77b4', '#2ca02c', '#d62728'], ['x motor', 'y motor', 'z motor'])):
                ax.plot(t, y[:, j], color='0.85', lw=1.0); ax.plot(t[:f + 1], y[:f + 1, j], color=c, lw=1.5, label=lab)
            ax.legend(loc='lower left', ncol=3, fontsize=9, frameon=False)
        if lim is not None:
            for sgn in ((1, -1) if y.ndim > 1 else (1,)):
                ax.axhline(sgn * lim, color='#c00000', ls='--', lw=1)
            ax.text(t[-1] * 0.995, lim, ltxt + '  ', color='#c00000', va='top', ha='right', fontsize=9)
        ax.axvline(t[f], color='0.5', lw=0.8)
        ax.set_xlim(0, t[-1]); ax.set_ylim(*yl); ax.set_title(ttl + ('   now: %.3g' % y[f] if y.ndim == 1 else ''), loc='left', weight='bold'); ax.grid(alpha=0.25)
    axs[-1].set_xlabel('time [s]')
    fig.texts.clear()
    fig.text(0.02, 0.955, 'TRIAX-500  |  duty-cycle simulation along the edges of the 500 mm workspace', fontsize=17, weight='bold', color='#1f3864')
    fig.text(0.02, 0.925, 't = %5.2f s   P = (%4.0f, %4.0f, %4.0f) mm   v = %.2f m/s   (max 0.5 m/s, 5 m/s², 3 kg payload)'
             % (t[f], *Pmm[f], np.linalg.norm(d['Pd'][f])), fontsize=12, family='monospace')
    fig.savefig('vframes/f%04d.png' % f)
    if f % 40 == 0: print(f, flush=True)
