"""DESRO P2 - solid FEA of the slider bracket (linear hexahedra, scikit-fem).
Clamped on the 4 carriage footprints (2 rails x 2 carriages), 1 kN at the joint seat.
A = first layout (web ahead of carriages, 15 mm plate)   F = final (web over front carriages, 30 mm plate)."""
import numpy as np, sys
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from skfem import *
from skfem.models.elasticity import linear_elasticity, lame_parameters
E, nu = 210e3, 0.3; CL, CW, RS = 70, 44, 60
def axis(bps, h):
    pts = [bps[0]]
    for a, b in zip(bps[:-1], bps[1:]):
        n = max(1, int(np.ceil((b - a) / h))); pts += list(np.linspace(a, b, n + 1)[1:])
    return np.unique(np.round(pts, 6))
def model(carr, plate, t, web_e, web_a, h):
    xs = [plate[0], plate[1], web_e[0], web_e[1], -35, 35] + sum([[c - CL/2, c + CL/2] for c in carr], [])
    xe = axis(sorted(set(xs)), h)
    ya = axis(sorted(set([-90, 90, -web_a/2, web_a/2, -RS-CW/2, -RS+CW/2, RS-CW/2, RS+CW/2])), h)
    z0 = -250 - t; zn = axis([z0, -250, -29], h)
    m = MeshHex.init_tensor(xe, ya, zn); c = m.p[:, m.t].mean(axis=1)
    keep = (c[2] < -250) | ((c[0] > web_e[0]) & (c[0] < web_e[1]) & (np.abs(c[1]) < web_a/2))
    m = m.remove_elements(np.nonzero(~keep)[0])
    e = ElementVector(ElementHex1()); ib = Basis(m, e, intorder=2)
    K = asm(linear_elasticity(*lame_parameters(E, nu)), ib)
    def foot(x):
        ok = np.isclose(x[2], z0) & (np.abs(np.abs(x[1]) - RS) <= CW/2 + 1e-9); ine = np.zeros_like(ok)
        for cc in carr: ine |= (x[0] >= cc - CL/2 - 1e-9) & (x[0] <= cc + CL/2 + 1e-9)
        return ok & ine
    fixed = ib.get_dofs(facets=m.facets_satisfying(foot)).all()
    top = m.facets_satisfying(lambda x: np.isclose(x[2], -29) & (np.abs(x[0]) <= 35 + 1e-9))
    return m, e, ib, K, fixed, top
def solve_dir(m, e, ib, K, fixed, top, k, area):
    fb = FacetBasis(m, e, facets=top, intorder=2)
    @LinearForm
    def load(v, w): return (1000.0 / area) * v.value[k]
    u = solve(*condense(K, asm(load, fb), D=fixed))
    tn = np.unique(m.facets[:, top].flatten())
    return u, 1000.0 / u[ib.nodal_dofs][k, tn].mean() * 1e3
cases = {'A  first layout: web ahead, plate 15 mm': dict(carr=(-95, -195), plate=(-235, 40), t=15, web_e=(-35, 35), web_a=60),
         'F  final: web over front carriages, plate 30 mm': dict(carr=(-95, -195), plate=(-235, 60), t=30, web_e=(-130, 60), web_a=80)}
res = {}
for lab, cs in cases.items():
    m, e, ib, K, fixed, top = model(h=6.0, **cs)
    uS, kS = solve_dir(m, e, ib, K, fixed, top, 1, 70 * cs['web_a'])
    uA, kA = solve_dir(m, e, ib, K, fixed, top, 0, 70 * cs['web_a'])
    res[lab] = (kS, kA, m, ib, uS)
    print('%-48s k_sideways %.2e  k_along_rail %.2e N/m  (%d el, %d dof)' % (lab, kS, kA, m.t.shape[1], K.shape[0])); sys.stdout.flush()
# figure: deformed final bracket under sideways load
fig = plt.figure(figsize=(12, 5), dpi=150)
vmax = max(np.linalg.norm(r[4][r[3].nodal_dofs], axis=0).max() for r in res.values())
for j, (lab, (kS, kA, m, ib, uS)) in enumerate(res.items()):
    ax = fig.add_subplot(1, 2, j + 1, projection='3d')
    U = uS[ib.nodal_dofs]; mag = np.linalg.norm(U, axis=0); sc = 40.0 / vmax
    bf = m.boundary_facets(); F = m.facets[:, bf]
    X = (m.p + sc * U)[:, F]                      # 3 x 4 x nf
    polys = np.transpose(X, (2, 1, 0)); col = mag[F].mean(0)
    pc = Poly3DCollection(polys, cmap='turbo', edgecolors='none'); pc.set_array(col); pc.set_clim(0, vmax)
    ax.add_collection3d(pc)
    ax.set_xlim(-240, 70); ax.set_ylim(-150, 150); ax.set_zlim(-300, 0); ax.set_box_aspect((310, 300, 300))
    ax.view_init(20, -60); ax.set_title('%s\nk_side = %.1e N/m (1 kN sideways, deformation x%.0f, same scale)' % (lab.split(':')[0], kS, sc), fontsize=9)
    ax.set_xlabel('along rail [mm]'); ax.set_ylabel('sideways [mm]'); ax.set_zlabel('height [mm]')
cb = fig.colorbar(pc, ax=fig.axes, shrink=0.6); cb.set_label('|u| [mm] @ 1 kN')
fig.savefig('figG_bracket_fea.png'); print('saved figG_bracket_fea.png')
