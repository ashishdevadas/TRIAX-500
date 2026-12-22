#include <math.h>
/* tris: N x 3 x 3 (x_px, y_px, depth); col: N x 3 floats 0..1; img: H x W x 3 floats (init background); zb: H x W init -1e30.
   Larger depth = nearer to the viewer. */
void raster(int N, const float *tris, const float *col, int W, int H, float *img, float *zb) {
  for (int t = 0; t < N; t++) {
    const float *v = tris + 9 * t;
    float x0 = v[0], y0 = v[1], z0 = v[2], x1 = v[3], y1 = v[4], z1 = v[5], x2 = v[6], y2 = v[7], z2 = v[8];
    float area = (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0);
    if (fabsf(area) < 1e-12f) continue;
    int xa = (int)floorf(fminf(x0, fminf(x1, x2))), xb = (int)ceilf(fmaxf(x0, fmaxf(x1, x2)));
    int ya = (int)floorf(fminf(y0, fminf(y1, y2))), yb = (int)ceilf(fmaxf(y0, fmaxf(y1, y2)));
    if (xa < 0) xa = 0; if (ya < 0) ya = 0; if (xb > W - 1) xb = W - 1; if (yb > H - 1) yb = H - 1;
    float ia = 1.0f / area;
    for (int y = ya; y <= yb; y++) for (int x = xa; x <= xb; x++) {
      float px = x + 0.5f, py = y + 0.5f;
      float w0 = ((x1 - px) * (y2 - py) - (x2 - px) * (y1 - py)) * ia;
      float w1 = ((x2 - px) * (y0 - py) - (x0 - px) * (y2 - py)) * ia;
      float w2 = 1.0f - w0 - w1;
      if (w0 < -1e-6f || w1 < -1e-6f || w2 < -1e-6f) continue;
      float z = w0 * z0 + w1 * z1 + w2 * z2; int k = y * W + x;
      if (z > zb[k]) { zb[k] = z; img[3*k] = col[3*t]; img[3*k+1] = col[3*t+1]; img[3*k+2] = col[3*t+2]; }
    }
  }
}
