"""Lightened slider bracket: hollow welded-box web (wall tw), solid joint seat cap, plate t.
Returns stiffness (sideways, along rail), mass, and the robot deflection with it (VJM)."""
import numpy as np, sys
from skfem import *
from skfem.models.elasticity import linear_elasticity, lame_parameters
import sim_core as SC
E, nu = 210e3, 0.3; CL, CW, RS = 70, 44, 60; RHO = 7.85e-9
def axis(bps, h):
    pts = [bps[0]]
    for a, b in zip(bps[:-1], bps[1:]):
        n = max(1, int(np.ceil((b - a) / h))); pts += list(np.linspace(a, b, n + 1)[1:])
    return np.unique(np.round(pts, 6))
def model(t, tw, cap=20, carr=(-95, -195), plate=(-235, 60), web_e=(-130, 60), web_a=80, h=8.0, ztop=-29):
    xs = [plate[0], plate[1], web_e[0], web_e[1], -35, 35] + ([web_e[0] + tw, web_e[1] - tw] if tw else []) + sum([[c - CL/2, c + CL/2] for c in carr], [])
    xe = axis(sorted(set(xs)), h)
    ya = axis(sorted(set([-90, 90, -web_a/2, web_a/2] + ([-web_a/2 + tw, web_a/2 - tw] if tw else []) + [ -RS-CW/2, -RS+CW/2, RS-CW/2, RS+CW/2])), h)
    z0 = -250 - t; zn = axis([z0, -250, ztop - cap, ztop], h)
    m = MeshHex.init_tensor(xe, ya, zn); c = m.p[:, m.t].mean(axis=1)
    inweb = (c[0] > web_e[0]) & (c[0] < web_e[1]) & (np.abs(c[1]) < web_a/2) & (c[2] > -250)
    hole = np.zeros(c.shape[1], bool) if not tw else (c[0] > web_e[0] + tw) & (c[0] < web_e[1] - tw) & (np.abs(c[1]) < web_a/2 - tw) & (c[2] > -250) & (c[2] < ztop - cap)
    keep = (c[2] < -250) | (inweb & ~hole)
    m = m.remove_elements(np.nonzero(~keep)[0])
    e = ElementVector(ElementHex1()); ib = Basis(m, e, intorder=2)
    K = asm(linear_elasticity(*lame_parameters(E, nu)), ib)
    def foot(x):
        ok = np.isclose(x[2], z0) & (np.abs(np.abs(x[1]) - RS) <= CW/2 + 1e-9); ine = np.zeros_like(ok)
        for cc in carr: ine |= (x[0] >= cc - CL/2 - 1e-9) & (x[0] <= cc + CL/2 + 1e-9)
        return ok & ine
    fixed = ib.get_dofs(facets=m.facets_satisfying(foot)).all()
    top = m.facets_satisfying(lambda x: np.isclose(x[2], ztop) & (np.abs(x[0]) <= 35 + 1e-9))
    @BilinearForm
    def mass(u, v, w): return RHO * (u[0]*v[0] + u[1]*v[1] + u[2]*v[2])
    Mm = asm(mass, ib)
    return m, e, ib, K, Mm, fixed, top, web_a
def kdir(m, e, ib, K, fixed, top, k, area):
    fb = FacetBasis(m, e, facets=top, intorder=2)
    @LinearForm
    def load(v, w): return (1000.0 / area) * v.value[k]
    u = solve(*condense(K, asm(load, fb), D=fixed))
    tn = np.unique(m.facets[:, top].flatten())
    return 1000.0 / u[ib.nodal_dofs][k, tn].mean() * 1e3
def evaluate(t, tw, cap=20):
    m, e, ib, K, Mm, fixed, top, wa = model(t, tw, cap)
    kS = kdir(m, e, ib, K, fixed, top, 1, 70 * wa); kA = kdir(m, e, ib, K, fixed, top, 0, 70 * wa)
    mass = Mm.sum() / 3 * 1e3
    worst = np.array([SC.S - SC.A] * 3); d = SC.defl(worst, m=dict(SC.M, kbr=kS, kbe=kA))
    return kS, kA, mass, d
if __name__ == '__main__':
    import sys
    for arg in sys.argv[1:]:
        t, tw = [float(v) for v in arg.split(',')]; tw = tw or None
        kS, kA, mass, d = evaluate(t, tw)
        print('plate %2d mm, web wall %-5s: k_side %.2e  k_rail %.2e N/m  mass %5.1f kg  robot delta %.4f mm'
              % (t, 'solid' if not tw else '%d' % tw, kS, kA, mass, d * 1e3), flush=True)
