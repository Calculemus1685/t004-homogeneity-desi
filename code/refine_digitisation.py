"""Read the marker centres of the LRG curves in Fig. 4c (top, R25: density) and Fig. 9a (number of centres) of arXiv:2511.21585. digitise_slb.py takes the mean row of each image column, which turns
the curve into steps one marker wide. Here a row of equal discs, evenly spaced in log r, is fitted to the coloured pixels.
Usage: refine_digitisation.py SRC_DIR results/slb_digitised.json results/slb_lrg_markers.json"""
import json, sys
import numpy as np
from matplotlib.image import imread
from scipy.optimize import least_squares
src, dig, out = sys.argv[1:4]; col = np.array([0x94, 0x67, 0xbd])/255; res = {}
# figure: first decade of the x and y ticks, image box to search (top, bottom, left, right)
SPEC = dict(fig4c=(-2, -6, (300, 584, 144, 785)), fig9a=(-1, 0, (16, 510, 104, 762)))
for name, (dx, dy, (T, B, L, R)) in SPEC.items():
    d = json.load(open(dig))[name]; px, py = np.polyfit(d["xticks"], dx+np.arange(len(d["xticks"])), 1), np.polyfit(d["yticks"], dy+np.arange(len(d["yticks"])), 1)
    im = imread(f"{src}/{name}.png")[..., :3]; m = np.abs(im-col).max(2) < .08; m[:T] = m[B:] = False; m[:, :L] = m[:, R:] = False
    if name == "fig9a": m[380:, :200] = False                                           # legend
    A = np.clip(((1-im)*(1-col)).sum(2)/((1-col)**2).sum(), 0, 1)                       # coverage of the marker colour, 0 to 1
    near = np.zeros_like(m); ys, xs = np.nonzero(m)
    for a in range(-2, 3):
        for b in range(-2, 3): near[ys+a, xs+b] = True
    if name == "fig9a": near &= (im.max(2)-im.min(2) < .02) | (np.abs(im-col).max(2) < .3)   # leave out pixels of other curves
    Y, X = np.nonzero(near); t = A[Y, X]; c0 = np.array([ys[xs == j].mean() if (xs == j).any() else np.nan for j in range(im.shape[1])]); g = np.flatnonzero(np.isfinite(c0))
    def model(p, n):
        q = np.full(len(X), 1e9)
        for a, b in zip(p[0]+p[1]*np.arange(n), p[3:]): q = np.minimum(q, np.hypot(X-a, Y-b))
        return np.clip(p[2]-q+.5, 0, 1)
    best = None
    for n in range(50, 90):
        x0, x1 = g[0]+4., g[-1]-4.; p0 = np.r_[x0, (x1-x0)/(n-1), 4.5, np.interp(x0+(x1-x0)/(n-1)*np.arange(n), g, c0[g])]
        s = float(np.sum((model(p0, n)-t)**2))
        if best is None or s < best[0]: best = s, n, p0
    s, n, p0 = best; f = least_squares(lambda p: model(p, n)-t, p0, x_scale="jac", diff_step=1e-4, max_nfev=80); p = f.x
    r = 10**np.polyval(px, p[0]+p[1]*np.arange(n)); v = 10**np.polyval(py, p[3:])
    res[name] = dict(markers=n, start_misfit=s, misfit=float(2*f.cost), pixels=len(t), spacing_px=p[1], disc_radius_px=p[2], step_dex=float(px[0]*p[1]), y_dex_per_px=float(-py[0]), r=r.tolist(), y=v.tolist())
    print(name, n, "markers; misfit", s, "->", 2*f.cost, "over", len(t), "pixels; spacing dex", px[0]*p[1], "r", r[[0, 1, -2, -1]], "y", v[[0, 1, -2, -1]])
json.dump(res, open(out, "w"), indent=1)
