"""Render the CAD model along the workspace-cube edge path -> MP4."""
import numpy as np, os, subprocess
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection
import desro_cad as D, export_render as R

s, a = D.P_['s'], D.P_['a']; c = np.array([s, s, s])
V = c + a * np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],[-1,-1,-1],[-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1],[-1,-1,1]])
path = []
for k in range(len(V) - 1):
    t = np.linspace(0, 1, 24, endpoint=False); s5 = 10*t**3 - 15*t**4 + 6*t**5
    path += list(V[k] + s5[:, None] * (V[k+1] - V[k]))
path.append(V[-1]); path = np.array(path)
fixed = D.build_fixed(); FT, FC = [], []
for k, sh in fixed.items():
    tr = R.mesh(sh); FT.append(tr); FC.append(R.shade(tr, D.color_of(k)))
FT = np.concatenate(FT); FC = np.concatenate(FC)
lim_lo, lim_hi = FT.reshape(-1, 3).min(0), FT.reshape(-1, 3).max(0)
cen = (lim_lo + lim_hi) / 2; rad = (lim_hi - lim_lo).max() / 2
os.makedirs('frames', exist_ok=True)
fig = plt.figure(figsize=(8, 7.2), dpi=120)
for f, p in enumerate(path):
    fig.clf(); ax = fig.add_subplot(111, projection='3d')
    mov = D.build_moving(p); T, C = [FT], [FC]
    for k, sh in mov.items():
        tr = R.mesh(sh, 2.5); T.append(tr); C.append(R.shade(tr, D.color_of(k)))
    ax.add_collection3d(Poly3DCollection(np.concatenate(T), facecolors=np.concatenate(C), edgecolors='none'))
    ax.add_collection3d(Line3DCollection(R.cube_edges(c, a), colors='k', linestyles='dashed', linewidths=0.7))
    ax.plot(*path[:f+1].T, 'r-', lw=1.2)
    ax.set_xlim(cen[0]-rad, cen[0]+rad); ax.set_ylim(cen[1]-rad, cen[1]+rad); ax.set_zlim(cen[2]-rad, cen[2]+rad)
    ax.set_box_aspect((1, 1, 1)); ax.view_init(26, 45); ax.set_axis_off()
    ax.set_title('DESRO P2 - Orthoglide-type PM   P = (%.0f, %.0f, %.0f) mm' % tuple(p), fontsize=10)
    fig.savefig('frames/f%04d.png' % f)
subprocess.run(['ffmpeg', '-v', 'error', '-y', '-framerate', '24', '-i', 'frames/f%04d.png',
                '-c:v', 'libx264', '-preset', 'veryfast', '-crf', '20', '-pix_fmt', 'yuv420p',
                '-vf', 'pad=ceil(iw/2)*2:ceil(ih/2)*2', 'orthoglide_p2_cad_animation.mp4'], check=True)
print('video written, frames', len(path))
