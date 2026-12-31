"""Phase 5: moving against fixed centres in every redshift range and sky strip of vary.py. If centres moving outward cause the decline, fixing them removes it everywhere.
Procedure S (d_L, full spheres, volume) on all LRGs; fixed = centres whose sphere of the interval's upper radius fits. Usage: fixed_centres_ranges.py PROJECT_DIR OUT.json"""
import json, sys; P, out = sys.argv[1:3]; sys.path.insert(0, f"{P}/code")
import numpy as np, lib
R = json.load(open(f"{P}/results/vary_data.json"))["regions"]; res = {}; J = dict(J2=(100, 200), J3=(200, 300)); G = {}
for cap in ("NGC", "SGC"): ra, de, z = [np.load(f"{P}/data/desi/v1.5/LRG_{cap}_dat/{c}.npy").astype(float) for c in ("RA", "DEC", "Z")]; G[cap] = ((ra+(180 if cap == "SGC" else 0)) % 360, de, z)
for n, q in R.items():
    ra, de, z = G[q["cap"]]; b, (z0, z1) = q["box"], q["z"]; k = (ra >= b[0]) & (ra < b[1]) & (de >= b[2]) & (de < b[3]) & (z > z0) & (z < z1); ra, de, z = ra[k], de[k], z[k]; d = lib.z2d(z, "dl"); a, e = np.radians(ra), np.radians(de)
    x = np.c_[np.cos(e)*np.cos(a), np.cos(e)*np.sin(a), np.sin(e)]*d[:, None]; E = lib.edge_distance(ra, de, d, b, *lib.z2d(np.array([z0, z1]), "dl")); res[n] = {}
    for j, (r0, r1) in J.items():
        r = np.array([r0, r1], float); i = np.flatnonzero(E >= r0); f = E[i] >= r1
        if f.sum() < 300: res[n][j] = None; continue
        c = lib.count(x[i], x, r, rlim=E[i])-1; m0, m1, f0 = c[:, 0].mean(), c[f, 1].mean(), c[f, 0].mean(); g = lambda u, v: float(-np.log(v/u*(r0/r1)**3)/np.log(r1/r0))
        res[n][j] = dict(moving=g(m0, m1), fixed=g(f0, m1), centres=[int(len(i)), int(f.sum())], mean_z=[float(z[i].mean()), float(z[i][f].mean())])
    print("%-20s" % n, {j: v and {a: round(v[a], 3) for a in ("moving", "fixed")} | {"n": v["centres"][1], "z": [round(t, 3) for t in v["mean_z"]]} for j, v in res[n].items()}, flush=True)
json.dump(res, open(out, "w"), indent=1)
