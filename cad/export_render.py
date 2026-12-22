"""Export STEP assemblies and render report images of the DESRO P2 CAD model."""
import itertools, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection
import desro_cad as D

s, a = D.P_['s'], D.P_['a']
POSES = {'centre': np.array([s, s, s]),
         'worst_corner': np.array([s - a] * 3),
         'far_corner': np.array([s + a] * 3)}
LIGHT = np.array([0.4, 0.3, 0.85]); LIGHT /= np.linalg.norm(LIGHT)

def mesh(shape, tol=1.5):
    v, t = shape.tessellate(tol, 0.3)
    V = np.array([[q.x, q.y, q.z] for q in v]); T = np.array(t)
    return V[T]

def shade(tr, base):
    nrm = np.cross(tr[:, 1] - tr[:, 0], tr[:, 2] - tr[:, 0])
    nrm /= np.linalg.norm(nrm, axis=1, keepdims=True) + 1e-12
    sh = 0.45 + 0.55 * np.abs(nrm @ LIGHT)
    return np.clip(np.array(base)[None, :] * sh[:, None], 0, 1)

def cube_edges(c, a):
    V = np.array([c + a * np.array(q) for q in itertools.product((-1, 1), repeat=3)])
    E = [(i, j) for i, j in itertools.combinations(range(8), 2) if np.sum(np.abs(V[i] - V[j]) > 1) == 1]
    return [[V[i], V[j]] for i, j in E]

def render(p, fname, title, elev=28, azim=45):
    shapes = {**D.build_fixed(), **D.build_moving(p)}
    fig = plt.figure(figsize=(10, 9), dpi=150); ax = fig.add_subplot(111, projection='3d')
    tris, cols = [], []
    for k, sh in shapes.items():
        tr = mesh(sh); tris.append(tr); cols.append(shade(tr, D.color_of(k)))
    tris = np.concatenate(tris); cols = np.concatenate(cols)
    ax.add_collection3d(Poly3DCollection(tris, facecolors=cols, edgecolors='none'))
    ax.add_collection3d(Line3DCollection(cube_edges(np.array([s, s, s]), a), colors='k',
                                         linestyles='dashed', linewidths=0.8))
    ax.scatter(*p, color='r', s=30, depthshade=False)
    allv = tris.reshape(-1, 3); lo, hi = allv.min(0), allv.max(0); c = (lo + hi) / 2; r = (hi - lo).max() / 2
    ax.set_xlim(c[0] - r, c[0] + r); ax.set_ylim(c[1] - r, c[1] + r); ax.set_zlim(c[2] - r, c[2] + r)
    ax.set_box_aspect((1, 1, 1)); ax.view_init(elev=elev, azim=azim)
    ax.set_xlabel('x [mm]'); ax.set_ylabel('y [mm]'); ax.set_zlabel('z [mm]')
    ax.set_title(title, fontsize=12)
    fig.tight_layout(); fig.savefig(fname); plt.close(fig)

if __name__ == '__main__':
    for name, p in POSES.items():
        D.export_assembly(p, f'orthoglide_p2_{name}.step')
    print('STEP written:', ', '.join(f'orthoglide_p2_{n}.step' for n in POSES))
    render(POSES['centre'], 'render_centre.png',
           'Orthoglide-type PM, platform at workspace centre (20, 20, 20) mm')
    render(POSES['worst_corner'], 'render_worst_corner.png',
           'Platform at worst corner (-230, -230, -230) mm', elev=20, azim=60)
    render(POSES['far_corner'], 'render_far_corner.png',
           'Platform at far corner (270, 270, 270) mm', elev=20, azim=30)
    print('renders written')
