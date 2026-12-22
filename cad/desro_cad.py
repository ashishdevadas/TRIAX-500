"""DESRO P2 - parametric CAD of the Orthoglide-type robot (CadQuery / OpenCascade).
Units: mm. Kinematic frame identical to the MATLAB modules:
  rail i along e_i, joint line J_i(rho) = off*n_i + rho*e_i,  n_i = e_{i+1}
  platform attachment C_i = P + off*n_i,  bar spacing / joint axis a_i = e_{i+2}
  constraint ||P - rho_i e_i|| = L   (offsets cancel: translational platform)
Run:  python desro_cad.py           -> STEP files, collision report, renders
"""
import itertools, json, sys
import numpy as np
import cadquery as cq
from OCP.BRepExtrema import BRepExtrema_DistShapeShape

# ------------------------------------------------------------------ parameters
P_ = dict(
    L=670.0, s=20.0, a=250.0,          # leg length, cube centre offset, cube half side
    off=90.0,                          # rail / attachment offset
    w=60.0,                            # half spacing of parallelogram bars (120 mm apart)
    Do=25.0, Di=21.0,                  # bar tube
    xl_r=10.0, xl_half=75.0,           # cross-link (joint shaft) radius, half length
    hous_a=40.0, hous_e=35.0, hous_n=30.0,   # joint housing half sizes (80 mm wide: bearing pair)
    plate=(-235.0, 60.0),              # slider plate extent along rail, rel. to joint centre
    carr=(-95.0, -195.0), carr_len=70.0, carr_w=44.0,   # carriage centres behind the joint (x2 rails)   # 2 carriages, 100 mm apart (size-20 class)
    rail_w=20.0, beam_w=80.0, beam_h=40.0,
    screw_d=20.0, screw_a=0.0, screw_n=-65.0,
    rail_sp=60.0,                      # two rails per axis at a = +-60 (120 mm apart)
    motor=80.0, motor_len=160.0,
    plat_r=15.0, hub_r=30.0,
    drop=220.0,
    nut=(-150.0, -100.0),               # ball nut extent along rail, rel. to joint
    plate_t=30.0, web=((-130.0, 60.0), 80.0),   # plate thickness, web extent along e, width along a [FEA-sized]                          # extra distance rail hardware -> joint line
)
E3 = np.eye(3)

def chain_axes(i):
    return E3[i], E3[(i + 2) % 3], E3[(i + 1) % 3]          # e (rail), a (joint axis), n (offset)

def ik(p, L):
    p = np.asarray(p, float)
    r2 = L**2 - (p @ p - p**2)
    return p - np.sqrt(r2)

def workspace_grid(n=11):
    g = np.linspace(-P_['a'], P_['a'], n) + P_['s']
    return np.array(list(itertools.product(g, g, g)))

def update_derived():
    global RHO, RHO_MIN, RHO_MAX, RAIL0, RAIL1
    RHO = np.array([ik(p, P_['L']) for p in workspace_grid()])
    RHO_MIN, RHO_MAX = RHO.min(), RHO.max()
    RAIL0 = RHO_MIN + P_['plate'][0] - 20.0                          # rail start (back)
    RAIL1 = RHO_MAX + P_['carr'][0] + P_['carr_len'] / 2 + 15.0      # rail end (front), behind the joint
update_derived()

# ------------------------------------------------------------------ geometry helpers
def box_local(i, origin, re, ra, rn):
    """axis-aligned box given ranges along (e_i, a_i, n_i) relative to origin"""
    e, a, n = chain_axes(i)
    corners = [origin + x * e + y * a + z * n for x in re for y in ra for z in rn]
    c = np.array(corners); lo, hi = c.min(0), c.max(0)
    return cq.Solid.makeBox(*(hi - lo), cq.Vector(*lo))

def cyl(p0, p1, r):
    p0, p1 = np.asarray(p0, float), np.asarray(p1, float)
    d = p1 - p0; h = np.linalg.norm(d)
    return cq.Solid.makeCylinder(r, h, cq.Vector(*p0), cq.Vector(*(d / h)))

def tube(p0, p1, ro, ri):
    return cyl(p0, p1, ro).cut(cyl(p0, p1, ri))

def bar_between(p0, p1, side=40.0):
    """square-section strut between two points (frame)"""
    return cyl(p0, p1, side / 2)

# ------------------------------------------------------------------ fixed parts
def build_fixed():
    parts = {}
    off = P_['off']
    for i in range(3):
        e, a, n = chain_axes(i)
        o = off * n                                  # joint line passes through o
        D = P_['drop']
        rs, rw = P_['rail_sp'], P_['rail_w'] / 2
        parts[f'rail_{i}'] = box_local(i, o, (RAIL0, RAIL1), (-rs - rw, -rs + rw), (-95 - D, -75 - D)).fuse(
                             box_local(i, o, (RAIL0, RAIL1), (rs - rw, rs + rw), (-95 - D, -75 - D)))
        parts[f'beam_{i}'] = box_local(i, o, (RAIL0 - P_['motor_len'] - 60, RAIL1),
                                       (-rs - 30, rs + 30), (-95 - P_['beam_h'] - D, -95 - D))
        sa, sn = P_['screw_a'], P_['screw_n'] - D
        s0 = o + (RAIL0 - 10) * e + sa * a + sn * n; s1 = o + RAIL1 * e + sa * a + sn * n
        parts[f'screw_{i}'] = cyl(s0, s1, P_['screw_d'] / 2)
        parts[f'bearing_blk_{i}'] = box_local(i, o, (RAIL0 - 40, RAIL0 - 10), (sa - 25, sa + 25), (-95 - D, -50 - D))
        nut_front = RHO_MAX + P_['nut'][1]
        parts[f'end_blk_{i}'] = box_local(i, o, (nut_front + 10, nut_front + 35), (sa - 20, sa + 20), (-95 - D, -50 - D))
        m = P_['motor']
        parts[f'motor_{i}'] = box_local(i, o, (RAIL0 - 40 - P_['motor_len'], RAIL0 - 40),
                                        (sa - m/2, sa + m/2), (sn - m/2, sn + m/2))
    # frame: triangle tying the back ends of the three beams
    ends = []
    for i in range(3):
        e, a, n = chain_axes(i)
        ends.append(off * n + (RAIL0 - P_['motor_len'] - 60) * e + (-95 - P_['beam_h'] / 2 - P_['drop']) * n)
    for i in range(3):
        parts[f'frame_strut_{i}'] = bar_between(ends[i], ends[(i + 1) % 3])
    return parts

# ------------------------------------------------------------------ moving parts at platform position p
def build_moving(p):
    p = np.asarray(p, float); rho = ik(p, P_['L']); off = P_['off']; parts = {}
    for i in range(3):
        e, a, n = chain_axes(i)
        J = off * n + rho[i] * e                      # slider joint centre
        C = p + off * n                               # platform joint centre
        D = P_['drop']
        rs = P_['rail_sp']
        t, (we, wa) = P_['plate_t'], P_['web']
        plate = box_local(i, J, P_['plate'], (-rs - 30, rs + 30), (-45 - D, -45 - D + t))
        if D > 0:   # web from the joint back over the front carriage pair (FEA-sized)
            plate = plate.fuse(box_local(i, J, we, (-wa/2, wa/2), (-46 - D + t, -29)))
        parts[f'plate_{i}'] = plate
        for k, (c, sg) in enumerate(itertools.product(P_['carr'], (-1, 1))):
            parts[f'carriage_{i}{k}'] = box_local(i, J, (c - P_['carr_len']/2, c + P_['carr_len']/2),
                                                 (sg*rs - P_['carr_w']/2, sg*rs + P_['carr_w']/2), (-80 - D, -45 - D))
        parts[f'nut_{i}'] = box_local(i, J, P_['nut'], (P_['screw_a'] - 18, P_['screw_a'] + 18), (-83 - D, -45 - D))
        hs = (-P_['hous_e'], P_['hous_e']), (-P_['hous_a'], P_['hous_a']), (-P_['hous_n'], P_['hous_n'])
        parts[f'housing_s_{i}'] = box_local(i, J, (-P_['hous_e'], P_['hous_e']),
                                            (-P_['hous_a'], P_['hous_a']), (-30, P_['hous_n']))
        parts[f'xlink_s_{i}'] = cyl(J - P_['xl_half'] * a, J + P_['xl_half'] * a, P_['xl_r'])
        parts[f'xlink_p_{i}'] = cyl(C - P_['xl_half'] * a, C + P_['xl_half'] * a, P_['xl_r'])
        parts[f'housing_p_{i}'] = box_local(i, C, (-P_['hous_e'], P_['hous_e']),
                                            (-P_['hous_a'], P_['hous_a']), (-P_['hous_n'], P_['hous_n']))
        for k, sg in enumerate((-1, 1)):
            parts[f'bar_{i}{k}'] = tube(J + sg * P_['w'] * a, C + sg * P_['w'] * a, P_['Do']/2, P_['Di']/2)
        parts[f'arm_{i}'] = cyl(p, C, P_['plat_r'])
    parts['hub'] = cq.Solid.makeSphere(P_['hub_r'], cq.Vector(*p))
    return parts

# ------------------------------------------------------------------ collision check
def chain_of(name):
    tail = name.split('_')[-1]
    return int(tail[0]) if tail[:1].isdigit() else -1

INTENDED = {('carriage', 'rail'), ('nut', 'screw')}   # same-chain intended contacts

def kind(name):
    return name.split('_')[0]

def mindist(s1, s2):
    d = BRepExtrema_DistShapeShape(s1.wrapped, s2.wrapped)
    return d.Value() if d.IsDone() else np.nan

def bb_gap(b1, b2):
    gx = max(b1.xmin - b2.xmax, b2.xmin - b1.xmax, 0)
    gy = max(b1.ymin - b2.ymax, b2.ymin - b1.ymax, 0)
    gz = max(b1.zmin - b2.zmax, b2.zmin - b1.zmax, 0)
    return float(np.sqrt(gx*gx + gy*gy + gz*gz))

PLATFORM = ('hub', 'arm', 'housing_p', 'xlink_p')

def is_platform(name):
    return name == 'hub' or any(name.startswith(k) for k in PLATFORM)

def pairs_to_check(fixed, moving):
    out = []
    for m, f in itertools.product(moving, fixed):
        if chain_of(m) == chain_of(f) and (kind(m), kind(f)) in INTENDED:
            continue
        out.append((m, f, 'moving-fixed'))
    mv = list(moving)
    for x, y in itertools.combinations(mv, 2):
        cx, cy = chain_of(x), chain_of(y)
        if is_platform(x) and is_platform(y):
            continue                                   # one rigid body
        if cx == cy and cx >= 0 and not (is_platform(x) or is_platform(y)):
            continue                                   # same leg / slider assembly
        if (is_platform(x) and kind(y) == 'bar' and chain_of(y) == cx) or \
           (is_platform(y) and kind(x) == 'bar' and chain_of(x) == cy):
            continue                                   # bars pinned to own platform joint
        if (is_platform(x) and cy >= 0 and cx == cy) or (is_platform(y) and cx >= 0 and cx == cy):
            continue
        out.append((x, y, 'moving-moving'))
    return out

def collision_check(poses, margin=25.0):
    fixed = build_fixed(); fbb = {k: v.BoundingBox() for k, v in fixed.items()}
    worst = {}
    for p in poses:
        mov = build_moving(p); mbb = {k: v.BoundingBox() for k, v in mov.items()}
        allbb = {**fbb, **mbb}; allsh = {**fixed, **mov}
        for x, y, typ in pairs_to_check(fixed, mov):
            g = bb_gap(allbb[x], allbb[y])
            d = g if g > margin else mindist(allsh[x], allsh[y])
            key = (kind(x), kind(y), typ)
            if key not in worst or d < worst[key][0]:
                worst[key] = (d, x, y, tuple(np.round(p, 0)))
    return worst

# ------------------------------------------------------------------ exports
COLORS = dict(rail=(0.6,0.6,0.65), beam=(0.75,0.75,0.78), screw=(0.4,0.4,0.4), motor=(0.15,0.15,0.18),
              bearing=(0.5,0.5,0.5), end=(0.5,0.5,0.5), frame=(0.7,0.7,0.72), plate=(0.2,0.45,0.8),
              carriage=(0.85,0.55,0.1), nut=(0.55,0.35,0.1), housing=(0.25,0.6,0.35),
              xlink=(0.3,0.3,0.3), bar=(0.8,0.2,0.2), arm=(0.95,0.8,0.1), hub=(0.95,0.8,0.1))

def color_of(name):
    return COLORS.get(kind(name), (0.6, 0.6, 0.6))

def export_assembly(p, fname):
    asm = cq.Assembly(name='orthoglide_p2')
    for k, v in {**build_fixed(), **build_moving(p)}.items():
        asm.add(cq.Workplane().add(v), name=k, color=cq.Color(*color_of(k)))
    asm.save(fname, 'STEP')
    return asm

if __name__ == '__main__':
    print('rho range %.0f .. %.0f mm, rail %.0f .. %.0f mm (length %.0f), cube face %.0f mm'
          % (RHO_MIN, RHO_MAX, RAIL0, RAIL1, RAIL1 - RAIL0, P_['s'] - P_['a']))
    s, a = P_['s'], P_['a']
    corners = [np.array(c) + s for c in itertools.product((-a, a), repeat=3)]
    mids = []
    for c1, c2 in itertools.combinations(corners, 2):
        if np.count_nonzero(np.abs(c1 - c2) > 1) == 1: mids.append((c1 + c2) / 2)
    poses = corners + mids + [np.array([s, s, s])]
    worst = collision_check(poses)
    rep = sorted(worst.items(), key=lambda kv: kv[1][0])
    print('\nMinimum clearance per part-type pair over %d poses (mm):' % len(poses))
    for (k1, k2, typ), (d, x, y, p) in rep[:25]:
        flag = 'COLLISION' if d < 1e-6 else ('tight' if d < 10 else '')
        print('  %-10s vs %-12s %-14s %7.1f  (%s / %s @ %s) %s' % (k1, k2, typ, d, x, y, p, flag))
    json.dump({f'{k[0]}|{k[1]}|{k[2]}': [v[0], v[1], v[2], list(v[3])] for k, v in worst.items()},
              open('collision_report.json', 'w'), indent=1)
