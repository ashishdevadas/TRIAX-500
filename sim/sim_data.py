"""Per-frame data along the duty trajectory: kappa, VJM deflection, motor force/torque/speed, minimum clearance."""
import numpy as np, sys
sys.path.insert(0, '../cad')
from sim_core import *
import desro_cad as D

t, P, Pd, Pdd = trajectory(fps=30)
K = np.array([kappa(p) for p in P])
DF = np.array([defl(p) for p in P])
AC = [actuator(p, pd, pdd) for p, pd, pdd in zip(P, Pd, Pdd)]
F = np.array([a[1] for a in AC]); T = np.array([a[2] for a in AC]); N = np.array([a[3] for a in AC])
CL, PAIR, ALL = [], [], []
LEGK = ('bar', 'housing', 'arm', 'hub', 'xlink')
for k, p in enumerate(P):
    w = D.collision_check([p * 1e3])
    legp = {q: v for q, v in w.items() if q[0] in LEGK or q[1] in LEGK}   # legs and platform vs anything
    key = min(legp, key=lambda q: legp[q][0]); CL.append(legp[key][0]); PAIR.append('%s-%s' % (legp[key][1], legp[key][2]))
    ALL.append(min(v[0] for v in w.values()))
    if k % 50 == 0: print(k, round(CL[-1], 1), PAIR[-1], flush=True)
np.savez('sim_data.npz', t=t, P=P, Pd=Pd, Pdd=Pdd, K=K, DF=DF, F=F, T=T, N=N, CL=np.array(CL), PAIR=np.array(PAIR), ALL=np.array(ALL))
print('kappa max %.2f | defl max %.4f mm | |F| max %s N | |T| max %s Nm | rpm max %s | clearance min %.1f mm (%s)' % (
    K.max(), DF.max() * 1e3, np.abs(F).max(0).round(1), np.abs(T).max(0).round(2), np.abs(N).max(0).round(0),
    min(CL), PAIR[int(np.argmin(CL))]))
print('any pair min %.1f mm' % min(ALL))
