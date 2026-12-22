"""Render the CAD model along the workspace-cube edge path -> MP4 (z-buffer rendering)."""
import numpy as np, os, subprocess
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import desro_cad as D, export_render as R, cad_views as V, zrender as Z

s, a = D.P_['s'], D.P_['a']; c = np.array([s, s, s])
Vx = c + a * np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],[-1,-1,-1],[-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1],[-1,-1,1]])
path = []
for k in range(len(Vx) - 1):
    t = np.linspace(0, 1, 24, endpoint=False); s5 = 10*t**3 - 15*t**4 + 6*t**5
    path += list(Vx[k] + s5[:, None] * (Vx[k+1] - Vx[k]))
path.append(Vx[-1]); path = np.array(path)
VIEW, UP = np.array([1, 1, 0.8]), np.array([0, 0, 1.0]); dv, r, u = Z.basis(VIEW, UP)
FT, FC = [], []
for k, sh in D.build_fixed().items():
    tr = R.mesh(sh, 1.5); FT.append(tr); FC.append(np.tile(D.color_of(k), (len(tr), 1)))
FT, FC = np.concatenate(FT), np.concatenate(FC)
xy = np.stack([FT @ r, FT @ u], -1).reshape(-1, 2); lo, hi = xy.min(0) - 80, xy.max(0) + 80
cube = V.cube_lines(r, u); trace = np.stack([path @ r, path @ u], -1)
os.makedirs('frames', exist_ok=True)
fig = plt.figure(figsize=(9.6, 9.0), dpi=100); ax = fig.add_axes((0, 0, 1, 0.94))
for f, p in enumerate(path):
    TT, CC = [FT], [FC]
    for k, sh in D.build_moving(p).items():
        tr = R.mesh(sh, 2.0); TT.append(tr); CC.append(np.tile(D.color_of(k), (len(tr), 1)))
    img = Z.render(np.concatenate(TT), np.concatenate(CC), VIEW, UP, lo, hi, px_per_mm=0.55, ss=3)
    ax.clear(); ax.imshow(img, extent=(lo[0], hi[0], lo[1], hi[1]), interpolation='lanczos')
    ax.add_collection(LineCollection(cube, colors='k', linestyles=(0, (4, 3)), linewidths=0.6))
    ax.plot(*trace[:f + 1].T, color='#d62728', lw=1.5)
    ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1]); ax.set_aspect('equal'); ax.axis('off')
    fig.texts.clear(); fig.text(0.03, 0.955, 'TRIAX-500    P = (%.0f, %.0f, %.0f) mm' % tuple(p), fontsize=14, weight='bold', color='#1f3864')
    fig.savefig('frames/f%04d.png' % f)
subprocess.run(['ffmpeg', '-v', 'error', '-y', '-framerate', '24', '-i', 'frames/f%04d.png',
                '-c:v', 'libx264', '-preset', 'veryfast', '-crf', '20', '-pix_fmt', 'yuv420p',
                '-vf', 'pad=ceil(iw/2)*2:ceil(ih/2)*2', 'orthoglide_p2_cad_animation.mp4'], check=True)
print('video written, frames', len(path))
