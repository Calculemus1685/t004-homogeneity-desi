"""Phase 5: headline slopes recounted by a second program that shares no code with lib.py, exchange.py or spheres.c: pairs from scipy's KD-tree, distances by
direct integration, sphere-in-region test from planes and cones in Cartesian coordinates.
Usage: recount.py PROJECT_DIR OUT.json      LRG 0.4 < z < 0.8, v1.5, region RA 127-225, Dec -7..3, all galaxies; a random 12000 centres per radius for S, 20000 for H"""
import json, sys; P, out = sys.argv[1:3]
import numpy as np
from scipy.integrate import quad
from scipy.spatial import cKDTree
rd = lambda s, c: np.load(f"{P}/data/desi/v1.5/LRG_NGC_{s}/{c}.npy").astype(float)
def dist(z, om, h0):                                         # comoving distance on a grid by quadrature
    g = np.linspace(.39, .81, 300); d = [299792.458/h0*quad(lambda t: (om*(1+t)**3+1-om)**-.5, 0, x)[0] for x in g]; return np.interp(z, g, d)
def cart(ra, de, d): a, b = np.deg2rad(ra), np.deg2rad(de); return np.stack([d*np.cos(b)*np.cos(a), d*np.cos(b)*np.sin(a), d*np.sin(b)], 1)
def margin(x, dmin, dmax):
    """Distance to the boundary from the geometry of planes and cones in Cartesian coordinates."""
    d = np.linalg.norm(x, axis=1); rho = np.hypot(x[:, 0], x[:, 1]); m = [d-dmin, dmax-d]
    for t, s in ((127., 1), (225., -1)): a = np.deg2rad(t); m.append(s*(np.cos(a)*x[:, 1]-np.sin(a)*x[:, 0]))      # half planes of constant RA
    for t, s in ((-7., 1), (3., -1)): a = np.deg2rad(t); m.append(s*(np.cos(a)*x[:, 2]-np.sin(a)*rho))                # cones of constant Dec
    return np.min(m, 0)
g = {c: rd("dat", c) for c in ("RA", "DEC", "Z", "WEIGHT", "WEIGHT_FKP")}; k = (g["RA"] >= 127) & (g["RA"] < 225) & (g["DEC"] >= -7) & (g["DEC"] < 3) & (g["Z"] > .4) & (g["Z"] < .8); g = {c: v[k] for c, v in g.items()}
r = {c: rd("ran0", c) for c in ("RA", "DEC", "Z", "WEIGHT", "WEIGHT_FKP")}; k = (r["RA"] >= 127) & (r["RA"] < 225) & (r["DEC"] >= -7) & (r["DEC"] < 3) & (r["Z"] > .4) & (r["Z"] < .8) & (r["WEIGHT"] > 0); r = {c: v[k] for c, v in r.items()}
rng = np.random.default_rng(2024); res = dict(N=len(g["Z"])); fit = lambda R, n: float(-np.log(n[1]/n[0])/np.log(R[1]/R[0]))
lim = np.array([.4, .8]); dL = lambda z: (1+z)*dist(z, .3, 70.); dC = lambda z: dist(z, .3151917236644108, 100.); iv = json.load(open(f"{P}/results/exchange_data/LRG_NGC.json"))["intervals"]
for name, f, I in (("S", dL, iv["dl"]), ("S in comoving distance", dC, iv["com"])):
    x = cart(g["RA"], g["DEC"], f(g["Z"])); m = margin(x, *f(lim)); T = cKDTree(x); q = {}
    for R in sorted({t for i in I if i[0] in "JC" for t in I[i]}):
        c = np.flatnonzero(m >= R); a = c if len(c) <= 12000 else rng.choice(c, 12000, replace=False); n = (T.query_ball_point(x[a], R, return_length=True, workers=4)-1)/(4/3*np.pi*R**3); q[R] = (float(n.mean()), len(c))
    res[name] = dict(density={f"{R:.4f}": v for R, v in q.items()}, gamma={i: fit(I[i], [q[I[i][0]][0], q[I[i][1]][0]]) for i in I if i[0] in "JC"}); print(name, res[name]["gamma"], flush=True)
x, y = cart(g["RA"], g["DEC"], dC(g["Z"])), cart(r["RA"], r["DEC"], dC(r["Z"])); w, v = g["WEIGHT"]*g["WEIGHT_FKP"], r["WEIGHT"]*r["WEIGHT_FKP"]; A, B = cKDTree(x), cKDTree(y); c = rng.choice(len(x), 20000, replace=False); q = {}
for R in sorted({t for i in ("C2", "C3") for t in iv["com"][i]}):
    s = np.zeros(len(c)); t = np.zeros(len(c))
    for j in range(0, len(c), 500):
        for o, tr, ww in ((s, A, w), (t, B, v)): L = tr.query_ball_point(x[c[j:j+500]], R, workers=4); o[j:j+500] = [ww[l].sum() for l in L]
    q[R] = float(np.sum(w[c]*s/t)/w[c].sum())
res["H"] = dict(ratio={f"{R:.4f}": t for R, t in q.items()}, gamma={i: fit(iv["com"][i], [q[iv["com"][i][0]], q[iv["com"][i][1]]]) for i in ("C2", "C3")}); print("H", res["H"]["gamma"])
json.dump(res, open(out, "w"), indent=1)
