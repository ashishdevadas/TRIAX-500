"""Modal FEA of the final aluminium hollow-box bracket (30 mm plate, 10 mm walls, same outside shape as the CAD) with joint + half leg on the seat."""
import numpy as np
from scipy.sparse.linalg import eigsh
from scipy.sparse import diags
import bracket_light as BL
from sim_core import m_leg
BL.E = 70e3; BL.RHO = 2.7e-9
m, e, ib, K, Mm, fixed, top, wa = BL.model(30, 10)
print('mass %.2f kg' % (Mm.sum() / 3 * 1e3))
tn = np.unique(m.facets[:, top].flatten()); add = np.zeros(K.shape[0]); add[ib.nodal_dofs[:, tn].flatten()] = 0.5 * m_leg * 1e-3 / len(tn)
I = ib.complement_dofs(fixed)
w2, _ = eigsh(K[I][:, I], k=4, M=(Mm + diags(add))[I][:, I], sigma=0, which='LM')
f = np.sort(np.sqrt(np.abs(w2)) / 2 / np.pi); print('f1..f4', f.round(0)); np.savez('bracket_modal_al.npz', f=f)
kS = BL.kdir(m, e, ib, K, fixed, top, 1, 70 * wa); kA = BL.kdir(m, e, ib, K, fixed, top, 0, 70 * wa)
print('aluminium FEA stiffness: side %.2e rail %.2e N/m' % (kS, kA))
