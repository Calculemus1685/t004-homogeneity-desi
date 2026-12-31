"""Does S's decline come from the centres moving outward? Procedure S on the LRGs with the same centres at every radius: those whose sphere of 300 Mpc (d_L) fits.
Compared with S itself, on the data and on random points uniform in comoving volume (no clustering, no completeness). Usage: fixed_centres.py PROJECT_DIR OUT.json"""
import json, os, sys; P, out = os.path.abspath(sys.argv[1]), sys.argv[2]; sys.path.insert(0, f"{P}/code")
import numpy as np, lib, exchange as X
L = lambda c: np.load(f"{P}/data/desi/v1.5/LRG_NGC_dat/{c}.npy").astype(float); ra, de, z = L("RA"), L("DEC"), L("Z"); k = (ra >= 127) & (ra < 225) & (de >= -7) & (de < 3) & (z > .4) & (z < .8); r = np.arange(40, 311, 10.); lim = np.array([.4, .8])
v = lambda a, e: np.c_[np.cos(e)*np.cos(a), np.cos(e)*np.sin(a), np.sin(e)]; rng = np.random.default_rng(11); m = 1500000; s = np.sin(np.radians([-7, 3])); a, e = np.radians(127+98*rng.random(m)), np.arcsin(s[0]+rng.random(m)*(s[1]-s[0])); res = dict(r=r.tolist())
for nme, u, zz in (("data", v(np.radians(ra[k]), np.radians(de[k])), z[k]), ("uniform", v(a, e), X.uniform_z(m, .4, .8, "com", rng))):
    D = lib.z2d(zz, "dl"); E = lib.edge_distance(*lib.radec(u), D, lib.R25, *lib.z2d(lim, "dl")); x = u*D[:, None]; q = {}
    I = np.arange(len(zz)); I = I if nme == "data" else rng.choice(I, 200000, replace=False); g = lib.count(x[I[E[I] >= 40]], x, r, rlim=E[I[E[I] >= 40]])-1; Ei, zi = E[I[E[I] >= 40]], zz[I[E[I] >= 40]]; n = g/(4/3*np.pi*r**3)
    for w, ok in (("moving", Ei[:, None] >= r), ("fixed", np.repeat((Ei >= 300)[:, None], len(r), 1) & (r <= 300))):
        c = ok.sum(0); y = np.where(ok, n, 0).sum(0)/np.maximum(c, 1); y[c == 0] = np.nan; q[w] = dict(centres=c.tolist(), mean_z=[float(zi[ok[:, i]].mean()) if c[i] else None for i in range(len(r))], n=[float(t) if np.isfinite(t) else None for t in y], gamma={j: lib.slope(r, y, *b) for j, b in X.J.items()})
    res[nme] = q; print(nme, {w: {j: round(t, 3) for j, t in q[w]["gamma"].items()} for w in q}, "mean z of centres at 50, 100, 200, 300:", [round(q["moving"]["mean_z"][i], 3) for i in (1, 6, 16, 26)], "centres fixed", q["fixed"]["centres"][0])
json.dump(res, open(out, "w"), indent=1)
