"""Z-buffer rendering of tessellated CAD (replaces painter's sorting, which mis-orders long parts)."""
import numpy as np, ctypes, os, cv2
_lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libzbuf.so'))
_f = ctypes.POINTER(ctypes.c_float)
_lib.raster.argtypes = [ctypes.c_int, _f, _f, ctypes.c_int, ctypes.c_int, _f, _f]

def basis(d, up):
    d = np.asarray(d, float); d /= np.linalg.norm(d)
    r = np.cross(up, d); r /= np.linalg.norm(r); u = np.cross(d, r); return d, r, u

def shade(T, C, d):
    n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]); n /= np.linalg.norm(n, axis=1, keepdims=True) + 1e-12
    L = 0.55 * d + 0.45 * np.array([0.3, 0.2, 0.9]); L /= np.linalg.norm(L)
    return np.clip(C * (0.35 + 0.65 * np.abs(n @ L))[:, None], 0, 1)

def render(T, C, d, up, lo, hi, px_per_mm=1.0, ss=3, bg=1.0):
    """Returns RGB uint8 image covering view-plane box [lo, hi] (mm, in the (r, u) basis)."""
    d, r, u = basis(d, up)
    W = int(np.ceil((hi[0] - lo[0]) * px_per_mm)) * ss; H = int(np.ceil((hi[1] - lo[1]) * px_per_mm)) * ss
    sc = px_per_mm * ss
    X = (T @ r - lo[0]) * sc; Y = (hi[1] - T @ u) * sc; Z = T @ d
    tris = np.ascontiguousarray(np.stack([X, Y, Z], -1), dtype=np.float32)
    col = np.ascontiguousarray(shade(T, C, d), dtype=np.float32)
    img = np.full((H, W, 3), bg, np.float32); zb = np.full((H, W), -1e30, np.float32)
    _lib.raster(len(tris), tris.ctypes.data_as(_f), col.ctypes.data_as(_f), W, H, img.ctypes.data_as(_f), zb.ctypes.data_as(_f))
    img8 = (img * 255).astype(np.uint8)
    return cv2.resize(img8, (W // ss, H // ss), interpolation=cv2.INTER_AREA)
