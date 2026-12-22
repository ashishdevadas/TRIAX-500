"""TRIAX-500 shared models: kinematics, VJM stiffness (final hardware), inverse dynamics, duty trajectory.
Python port of matlab/p2_stiffness_vjm.m (Mrec parameters)."""
import numpy as np

I3 = np.eye(3)
L, S, A = 0.67, 0.02, 0.25          # leg length, workspace-centre offset, cube half-side [m]
G = 9.81

# final hardware (same values as Mrec in p2_stiffness_vjm.m)
M = dict(E=2.1e11, G=8.1e10, Do=0.025, Di=0.021, w=0.060, off=0.090,
         ka=1.03e8, kg=1e9, kgr=4e6, kroll=5.8e6, kjt=4e7, kjr=2.45e5,
         le=-0.145, ln=-0.283, kbr=3.25e7, kbe=4.82e7, bend=1.0)
# bracket: hollow aluminium box (EN AW-6082), 30 mm plate, 10 mm walls; FEA in bracket_modal_al.py


# ---------------------------------------------------------------- kinematics
def ik(p):
    r2 = L**2 - (p @ p - p**2)
    return p - np.sqrt(r2)

def jac(p):
    """A pdot = B rhodot ; returns A, B, Jinv = B^-1 A (rhodot = Jinv pdot)."""
    rho = ik(p)
    U = (p[None, :] - np.diag(rho)) / L
    Bd = np.diag(U).copy()
    return U, np.diag(Bd), U / Bd[:, None]

def kappa(p):
    return np.linalg.cond(jac(p)[2])


# ---------------------------------------------------------------- VJM stiffness
def _sk(v):
    return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])

def _Tm(Apt, P):
    T = np.eye(6); T[:3, 3:] = -_sk(P - Apt); return T

def _frame(x, yh):
    x = x / np.linalg.norm(x); y = yh - (yh @ x) * x; y /= np.linalg.norm(y)
    return np.c_[x, y, np.cross(x, y)]

def _addEl(Apt, R, c, p):
    Rb = np.zeros((6, 6)); Rb[:3, :3] = R; Rb[3:, 3:] = R
    T = _Tm(Apt, p); return T @ (Rb @ c @ Rb.T) @ T.T

def _beamK(Lb, E, Gs, Ab, I, J, bend):
    K = np.zeros((6, 6)); K[0, 0] = E * Ab / Lb; K[3, 3] = bend * Gs * J / Lb
    EI = bend * E * I
    Cz = np.array([[Lb**3 / (3 * EI), -Lb**2 / (2 * EI)], [-Lb**2 / (2 * EI), Lb / EI]])
    K[np.ix_([2, 4], [2, 4])] = np.linalg.inv(Cz); return K

def legK(p, i, m=M):
    e = I3[i]; a = I3[(i + 2) % 3]; nh = I3[(i + 1) % 3]; b = m['off'] * nh
    rho = ik(p); B = b + rho[i] * e; C = p + b; u = (C - B) / L
    Cl = np.zeros((6, 6)); R = _frame(e, a)
    Cl += _addEl(B, R, np.diag([1 / m['ka'], 0, 0, 0, 0, 0]), p)
    Bg = B + m['le'] * e + m['ln'] * nh
    Cl += _addEl(Bg, R, np.diag([0, 1 / m['kg'], 1 / m['kg'], 1 / m['kroll'], 1 / m['kgr'], 1 / m['kgr']]), p)
    Cl += _addEl(B, R, np.diag([1 / m['kbe'], 1 / m['kbr'], 1 / m['kbr'], 0, 0, 0]), p)
    Ra = _frame(a, u); cj = np.diag([1 / m['kjt']] * 3 + [0, 1 / m['kjr'], 1 / m['kjr']])
    Cl += _addEl(B, Ra, cj, p) + _addEl(C, Ra, cj, p)
    Rp = _frame(u, a)
    Ab = np.pi / 4 * (m['Do']**2 - m['Di']**2); Ib = np.pi / 64 * (m['Do']**4 - m['Di']**4)
    Kb = _beamK(L, m['E'], m['G'], Ab, Ib, 2 * Ib, m['bend'])
    Kp = np.zeros((6, 6))
    for sg in (-1, 1):
        Ti = np.linalg.inv(_Tm(np.array([0, sg * m['w'], 0]), np.zeros(3))); Kp += Ti.T @ Kb @ Ti
    idx = [0, 2, 3, 4, 5]; Cp = np.zeros((6, 6)); Cp[np.ix_(idx, idx)] = np.linalg.inv(Kp[np.ix_(idx, idx)])
    Cl += _addEl(C, Rp, Cp, p)
    v = Rp[:, 1]
    Jq = np.c_[np.r_[np.cross(a, p - B), a], np.r_[v, np.zeros(3)], np.r_[np.cross(a, p - C), a]]
    Mi = np.linalg.inv(np.block([[Cl, Jq], [Jq.T, np.zeros((3, 3))]]))
    return Mi[:6, :6]

def platK(p, m=M):
    return sum(legK(p, i, m) for i in range(3))

def compliance_tt(p, m=M):
    """3x3 translational compliance under pure force [m/N]."""
    C = np.linalg.inv(platK(p, m)); return (C[:3, :3] + C[:3, :3].T) / 2

def defl(p, F=10.0, m=M):
    return F * np.linalg.eigvalsh(compliance_tt(p, m))[-1]


# ---------------------------------------------------------------- masses and drive
m_plat = 3.0                                   # platform + tool + payload [kg]
Ab_bar = np.pi / 4 * (0.025**2 - 0.021**2); m_bar = Ab_bar * L * 7850
m_leg = 2 * m_bar + 0.6                        # two tubes + joint housings/bearings
m_eff = m_plat + 3 * 0.5 * m_leg               # half of each leg lumped on the platform
m_brk = 7.84                                   # aluminium bracket (FEA volume x 2700 kg/m^3)
m_sl = m_brk + 4 * 0.4 + 0.3 + 0.5 * m_leg     # bracket + 4 carriages + nut + half leg
lead, eta = 0.020, 0.9
J_rot = 1.55e-4 + 1.23e-4 + 0.1e-4             # rotor + screw (d20 x 1 m) + coupling [kg m^2]
SERVO = dict(T_rated=2.39, T_peak=7.16, n_rated=3000, n_max=5000)   # typical 750 W AC servo
g_vec = np.array([0, 0, -G])                   # z axis vertical

def actuator(p, pd, pdd, F_ext=np.zeros(3)):
    """Inverse dynamics (lumped masses, no friction). Returns slider speed, force, motor torque, speed rpm."""
    _, _, Ji = jac(p); rd = Ji @ pd
    h = 1e-6
    rdd = Ji @ pdd + (jac(p + h * pd)[2] - Ji) @ pd / h      # rho_ddot = Jinv pdd + Jinv_dot pd
    Fp = m_eff * (pdd - g_vec) - F_ext                      # force the legs must apply on the platform
    tau = np.linalg.solve(Ji.T, Fp)                         # power balance: tau . rhodot = Fp . pdot
    tau = tau + m_sl * (rdd + G * I3[2])                    # slider inertia; z slider also lifts its weight
    T = tau * lead / (2 * np.pi * eta) + J_rot * rdd * 2 * np.pi / lead
    n = rd / lead * 60
    return rd, tau, T, n


# ---------------------------------------------------------------- duty trajectory
CUBE = S + A * np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],[-1,-1,-1],[-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1],[-1,-1,1]])

def edge_profile(Ld, vmax=0.5, amax=5.0):
    """Smooth trapezoidal profile (sin^2 acceleration ramps). Returns duration and s(t), v(t), a(t)."""
    ta = 2 * vmax / amax; da = vmax * ta / 2
    tc = (Ld - 2 * da) / vmax; T = 2 * ta + tc
    def f(t):
        if t < ta:
            a = amax * np.sin(np.pi * t / ta)**2
            v = amax * (t / 2 - ta / (4 * np.pi) * np.sin(2 * np.pi * t / ta))
            s = amax * (t**2 / 4 + ta**2 / (8 * np.pi**2) * (np.cos(2 * np.pi * t / ta) - 1))
            return s, v, a
        if t < ta + tc:
            return da + vmax * (t - ta), vmax, 0.0
        s, v, a = f(T - t); return Ld - s, v, -a
    return T, f

def trajectory(fps=30, vmax=0.5, amax=5.0):
    """Path along the cube edges. Returns t, P, Pd, Pdd (N x 3)."""
    t_all, P, Pd, Pdd = [], [], [], []; t0 = 0.0
    for k in range(len(CUBE) - 1):
        d = CUBE[k + 1] - CUBE[k]; Ld = np.linalg.norm(d); u = d / Ld
        T, f = edge_profile(Ld, vmax, amax)
        for t in np.arange(0, T, 1 / fps):
            s, v, a = f(t); t_all.append(t0 + t); P.append(CUBE[k] + s * u); Pd.append(v * u); Pdd.append(a * u)
        t0 += T
    t_all.append(t0); P.append(CUBE[-1]); Pd.append(np.zeros(3)); Pdd.append(np.zeros(3))
    return np.array(t_all), np.array(P), np.array(Pd), np.array(Pdd)


if __name__ == '__main__':
    worst = np.array([S - A] * 3)
    print('kappa worst corner %.3f' % kappa(worst))
    print('VJM deflection worst corner %.4f mm (MATLAB p2_stiffness_vjm.m, final hardware: 0.0562)' % (defl(worst) * 1e3))
    g = np.linspace(-A, A, 9) + S
    print('max over 9^3 grid %.4f mm' % (max(defl(np.array([x, y, z])) for x in g for y in g for z in g) * 1e3))
    print('masses: bar %.2f kg, leg %.2f, m_eff %.2f, slider %.2f' % (m_bar, m_leg, m_eff, m_sl))
