"""Clean CAD views (no plot axes): front, side, top, isometric + A3 GA drawing with dimensions."""
import numpy as np, datetime, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection
import desro_cad as D, export_render as R, zrender as Z
s, a = D.P_['s'], D.P_['a']

def scene(p, tol=1.2):
    T, C = [], []
    for k, sh in {**D.build_fixed(), **D.build_moving(p)}.items():
        tr = R.mesh(sh, tol); T.append(tr); C.append(np.tile(D.color_of(k), (len(tr), 1)))
    return np.concatenate(T), np.concatenate(C)

def project(T, C, d, up):
    d = np.asarray(d, float); d /= np.linalg.norm(d)
    r = np.cross(up, d); r /= np.linalg.norm(r); u = np.cross(d, r)
    P2 = np.stack([T @ r, T @ u], -1); depth = (T @ d).mean(1)
    n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]); n /= np.linalg.norm(n, axis=1, keepdims=True) + 1e-12
    L = 0.55 * d + 0.45 * np.array([0.3, 0.2, 0.9]); L /= np.linalg.norm(L)
    sh = 0.35 + 0.65 * np.abs(n @ L)
    o = np.argsort(depth)
    return P2[o], np.clip(C[o] * sh[o, None], 0, 1), r, u

def cube_lines(r, u):
    V = np.array([[s + a*i, s + a*j, s + a*k] for i in (-1, 1) for j in (-1, 1) for k in (-1, 1)])
    E = [(i, j) for i in range(8) for j in range(i + 1, 8) if np.sum(np.abs(V[i] - V[j]) > 1) == 1]
    return [[(V[i] @ r, V[i] @ u), (V[j] @ r, V[j] @ u)] for i, j in E]

def draw(ax, T, C, d, up, title, dims=False, cube=False, pxmm=1.6):
    dd, r, u = Z.basis(d, up)
    xy = np.stack([T @ r, T @ u], -1).reshape(-1, 2); lo, hi = xy.min(0), xy.max(0)
    img = Z.render(T, C, d, up, lo - 5, hi + 5, px_per_mm=pxmm)
    ax.imshow(img, extent=(lo[0] - 5, hi[0] + 5, lo[1] - 5, hi[1] + 5), interpolation='lanczos', zorder=1)
    if cube: ax.add_collection(LineCollection(cube_lines(r, u), colors='k', linestyles=(0, (4, 3)), linewidths=0.6, zorder=2))
    ax.set_xlim(lo[0] - 90, hi[0] + 60); ax.set_ylim(lo[1] - 110, hi[1] + 60)
    ax.set_aspect('equal'); ax.axis('off')
    ax.set_title(title, fontsize=10, weight='bold', loc='left')
    if dims:
        def dim(p0, p1, off, txt, vert=False):
            if vert:
                ax.annotate('', (off, p0), (off, p1), arrowprops=dict(arrowstyle='<|-|>', lw=0.6, mutation_scale=7))
                ax.text(off - 15, (p0 + p1) / 2, txt, rotation=90, ha='right', va='center', fontsize=7)
            else:
                ax.annotate('', (p0, off), (p1, off), arrowprops=dict(arrowstyle='<|-|>', lw=0.6, mutation_scale=7))
                ax.text((p0 + p1) / 2, off - 12, txt, ha='center', va='top', fontsize=7)
        dim(lo[0], hi[0], lo[1] - 55, '%.0f' % (hi[0] - lo[0]))
        dim(lo[1], hi[1], lo[0] - 45, '%.0f' % (hi[1] - lo[1]), vert=True)
    return lo, hi

if __name__ == '__main__':
    p = np.array([s, s, s]); T, C = scene(p)
    views = [((0, -1, 0), (0, 0, 1), 'FRONT VIEW'), ((1, 0, 0), (0, 0, 1), 'SIDE VIEW (from +x)'),
             ((0, 0, 1), (0, 1, 0), 'TOP VIEW'), ((1, 1, 0.8), (0, 0, 1), 'ISOMETRIC VIEW')]
    # report figure: 2x2 clean views
    fig, axs = plt.subplots(2, 2, figsize=(11, 10.5), dpi=170)
    for ax, (d, up, t) in zip(axs.flat, views): draw(ax, T, C, d, up, t)
    fig.subplots_adjust(wspace=0.02, hspace=0.08); fig.savefig('views_4.png', bbox_inches='tight'); plt.close(fig)
    # workspace figure: cube shown, centre and worst corner
    Tw, Cw = scene(np.array([s - a] * 3))
    fig, axs = plt.subplots(1, 2, figsize=(13, 6.5), dpi=170)
    draw(axs[0], T, C, (1, 1, 0.8), (0, 0, 1), 'Platform at workspace centre', cube=True)
    draw(axs[1], Tw, Cw, (1, 1, 0.8), (0, 0, 1), 'Platform at worst corner (-230, -230, -230) mm', cube=True)
    fig.subplots_adjust(wspace=0.02); fig.savefig('workspace_cube.png', bbox_inches='tight'); plt.close(fig)
    # A3 GA drawing
    fig = plt.figure(figsize=(16.54, 11.69), dpi=150)
    fig.add_artist(plt.Rectangle((0.01, 0.015), 0.98, 0.97, fill=False, lw=1.5, transform=fig.transFigure))
    pos = [(0.03, 0.50, 0.30, 0.44), (0.35, 0.50, 0.30, 0.44), (0.03, 0.04, 0.30, 0.44), (0.35, 0.04, 0.30, 0.44)]
    for (d, up, t), ps in zip(views, pos):
        ax = fig.add_axes(ps); draw(ax, T, C, d, up, t, dims=(t != 'ISOMETRIC VIEW'))
    axt = fig.add_axes((0.68, 0.04, 0.30, 0.90)); axt.axis('off')
    rows = [('Architecture', 'Orthoglide-type 3-PRPaR'), ('Workspace', 'cube 500 mm (dashed)'),
            ('Leg length', '670 mm, 2 x tube 25x2'), ('Slider stroke', '619 mm'),
            ('Rails', '2 x size 20 per axis, 829 mm'), ('Ball screw', 'd20 lead 20, 750 W servo'),
            ('Joint bracket', 'Al box 220 mm, 30 mm plate, 10 mm walls'), ('Revolute joints', '7204 pair, 70 mm spread'),
            ('kappa max', '6.49'), ('Deflection @ 10 N', '0.056 mm'), ('Min. clearance', '20 mm')]
    y = 0.98; axt.text(0, y, 'MAIN DATA', fontsize=12, weight='bold'); y -= 0.045
    for k, v in rows:
        axt.text(0, y, k, fontsize=9, weight='bold'); axt.text(0.42, y, v, fontsize=9); y -= 0.034
    axt.add_patch(plt.Rectangle((0, 0), 1, 0.2, fill=False, lw=1.2, transform=axt.transAxes))
    for yy in (0.13, 0.07): axt.plot([0, 1], [yy, yy], 'k-', lw=0.6, transform=axt.transAxes)
    axt.text(0.03, 0.16, 'DESRO Project 2 - Orthoglide-type PM', fontsize=11, weight='bold', transform=axt.transAxes)
    axt.text(0.03, 0.095, 'General arrangement   |   mm   |   not to scale', fontsize=9, transform=axt.transAxes)
    axt.text(0.03, 0.035, 'ECN M1 CORO  |  A. Devadas  |  Rev B  %s' % datetime.date.today(), fontsize=9, transform=axt.transAxes)
    fig.savefig('GA_drawing_A3.pdf'); fig.savefig('GA_drawing_A3.png', dpi=110); plt.close(fig)
    print('views written')
