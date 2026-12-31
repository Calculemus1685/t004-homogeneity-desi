"""Digitise two figures of arXiv:2511.21585 by curve colour: Fig. 9a (number of centres) and Fig. 4c top (density, R25).

Usage: digitise_slb.py SRC_DIR OUT.json
Axes are calibrated on the major tick marks in the image (longest dark runs just outside the frame).
Curve value at an image column = mean row of the pixels of that colour. The markers are ~8 px wide, so features
narrower than that are smoothed, and the last marker centre lies ~4 px left of the last coloured column.
"""
import json, sys
import numpy as np
from matplotlib.image import imread
src, out = sys.argv[1:3]
COL = dict(VL2="1f77b4", VL3="ff7f0e", VL4="2ca02c", VL5="d62728", LRG="9467bd")
rgb = lambda h: np.array([int(h[i:i+2], 16) for i in (0, 2, 4)])/255.
def runs(v):
    i = np.where(v)[0]
    return [float(g.mean()) for g in np.split(i, np.where(np.diff(i) > 1)[0]+1)] if len(i) else []
res = {}
# file, frame (left,right,top,bottom), decade labels of the major ticks (from the printed axis labels), legend box to exclude
SPEC = dict(fig9a=("fig9a.png", (103, 763, 15, 511), range(-1, 4), range(0, 6), (103, 200, 380, 511)),
            fig4c=("fig4c.png", (143, 785, 15, 585), range(-2, 3), range(-6, 1), (615, 785, 15, 160)))
for name, (f, (L, R, T, B), xd, yd, leg) in SPEC.items():
    im = imread(f"{src}/{f}")[..., :3]; dark = im.max(axis=2) < .5
    # fig4c shares its x axis: tick marks sit under the lower panel (frame bottom at row 911)
    base = B if name == "fig9a" else 911
    for off in (4, 3, 2):
        xt = [x for x in runs(dark[base+off, :]) if L-2 <= x <= R+2]
        yt = [y for y in runs(dark[:, L-off]) if T-2 <= y <= B+2][::-1]
        if len(xt) >= len(xd) and len(yt) >= len(yd): break
    r = dict(offset=off, xticks=xt, yticks=yt)
    res[name] = r
    if len(xt) != len(xd) or len(yt) != len(yd):
        print(name, "tick mismatch", off, xt, yt); continue
    px, py = np.polyfit(xt, list(xd), 1), np.polyfit(yt, list(yd), 1)
    r["resid_dex"] = [float(np.abs(np.polyval(px, xt)-list(xd)).max()), float(np.abs(np.polyval(py, yt)-list(yd)).max())]
    r["curves"] = {}
    for k, c in COL.items():
        m = np.abs(im - rgb(c)).max(axis=2) < .08
        m[:T+1] = m[B-1:] = False; m[:, :L+1] = m[:, R:] = False
        m[leg[2]:leg[3], leg[0]:leg[1]] = False
        cols = [j for j in range(L, R) if m[:, j].sum() >= 2]
        x = 10**np.polyval(px, cols); y = 10**np.polyval(py, [np.where(m[:, j])[0].mean() for j in cols])
        r["curves"][k] = dict(x=x.tolist(), y=y.tolist())
        print(name, k, "x range %.3g..%.4g" % (x[0], x[-1]), "first y %.3g" % y[0], "last y %.3g" % y[-1])
    print(name, "calibration residual (dex)", r["resid_dex"])
json.dump(res, open(out, "w"))
if "curves" in res["fig4c"]:
    for k, c in res["fig4c"]["curves"].items():
        x, y = np.array(c["x"]), np.array(c["y"])
        print(k, [(g, float("%.3g" % np.exp(np.interp(np.log(g), np.log(x), np.log(y))))) for g in (10, 20, 50, 100, 200, 300, 390) if g < x[-1]])
