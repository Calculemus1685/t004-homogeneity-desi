"""Phase 5: Sylos Labini & Antal's estimator on DESI's own random points (LRG, v1.5, file 0), which they report to be 'consistent with those of a uniform distribution'.
Region R25, 0.4 < z < 0.8, full spheres, count/volume, in d_L and in comoving distance. Points are drawn with probability proportional to their completeness weight ('weighted') or at random ('plain'); 5 draws of as many points as galaxies.
Usage: s_on_randoms.py PROJECT_DIR OUT.json"""
import json, sys; P, out = sys.argv[1:3]; sys.path.insert(0, f"{P}/code")
import numpy as np, lib
ra, de, z, w = [np.load(f"{P}/data/desi/v1.5/LRG_NGC_ran0/{c}.npy").astype(float) for c in ("RA", "DEC", "Z", "WEIGHT")]; b = lib.R25; k = (ra >= b[0]) & (ra < b[1]) & (de >= b[2]) & (de < b[3]) & (z > .4) & (z < .8) & (w > 0); ra, de, z, w = ra[k], de[k], z[k], w[k]
iv = json.load(open(f"{P}/results/exchange_data/LRG_NGC.json"))["intervals"]; RAD = dict(dl=np.arange(40, 311, 10.), com=np.arange(16, 113, 4.)); res = dict(randoms=len(z), points=244366, gamma={}, density={}); a, e = np.radians(ra), np.radians(de); u = np.c_[np.cos(e)*np.cos(a), np.cos(e)*np.sin(a), np.sin(e)]
for n, p in (("weighted", w/w.sum()), ("plain", None)):
    for sp in ("dl", "com"):
        I = [i for i in iv[sp] if i[0] in "JC"]; G = []; Y = []
        for s in range(5):
            j = np.random.default_rng([61, s]).choice(len(z), 244366, replace=False, p=p); d = lib.z2d(z[j], sp); E = lib.edge_distance(ra[j], de[j], d, b, *lib.z2d(np.array([.4, .8]), sp)); y = lib.full_spheres(u[j]*d[:, None], E, RAD[sp], cap=60000, rng=np.random.default_rng(s))[0]; G.append([lib.slope(RAD[sp], y, *iv[sp][i]) for i in I]); Y.append(y)
        G = np.array(G); res["gamma"][f"{n} {sp}"] = {i: [float(G[:, t].mean()), float(G[:, t].std(ddof=1))] for t, i in enumerate(I)}; res["density"][f"{n} {sp}"] = dict(r=RAD[sp].tolist(), n=np.mean(Y, 0).tolist()); print(n, sp, res["gamma"][f"{n} {sp}"], flush=True)
json.dump(res, open(out, "w"), indent=1)
