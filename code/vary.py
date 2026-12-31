"""Phase 5: the same four measurements under varied sample, volume, sky region and distance law, on DESI or on homogeneous clustered mocks (class b).
Usage: vary.py PROJECT_DIR data                                 -> results/vary_data.json
       vary.py PROJECT_DIR mock CAP FIRST LAST                  -> results/mocks_vary/CAP/SEED.npz   (CAP = NGC | SGC; restartable)
Measurements: S (d_L, full spheres, volume), Sc (the same in comoving distance), FR (comoving, full spheres, random count), H (Howlett et al. as published, inside the region).
Mocks NGC are the galaxies of phase 2 and 4 (same seeds). SGC: same recipe, southern selection, LRG amplitude. The southern cap is turned by 180 degrees in RA, so that no region crosses RA = 0."""
import json, os, sys, time; P, mode = os.path.abspath(sys.argv[1]), sys.argv[2]; sys.path.insert(0, f"{P}/code")
import numpy as np, healpy as hp, lib, exchange as X
from astropy.cosmology import FlatLambdaCDM
lib.Survey.SPEC["LRG_SGC"] = ("LRG_SGC", "LRG_SGC", .4, .8, 398089, "nz")
# ---- regions: cap, (RA0, RA1, Dec0, Dec1), z range. Chosen from the map of random points and from the papers, before any galaxy was counted in them
R25 = lib.R25
REG = {"base": ("NGC", R25, .4, .8), "z 0.4-0.7": ("NGC", R25, .4, .7), "z 0.5-0.8": ("NGC", R25, .5, .8), "z 0.4-0.6": ("NGC", R25, .4, .6), "z 0.6-0.8": ("NGC", R25, .6, .8),
       "west half": ("NGC", (127., 176., -7., 3.), .4, .8), "east half": ("NGC", (176., 225., -7., 3.), .4, .8), "south half": ("NGC", (127., 225., -7., -2.), .4, .8), "north half": ("NGC", (127., 225., -2., 3.), .4, .8),
       "R3": ("NGC", (195., 229., -3., 5.), .4, .8), "R7": ("NGC", (130., 142., -3., 5.), .4, .8), "strip Dec 30-40": ("NGC", (185., 250., 30., 40.), .4, .8), "southern cap strip": ("SGC", (130., 220., -5., 5.), .4, .8)}
# ---- distance laws, Mpc/h: comoving with another matter density, and the linear Hubble law
for k, om in (("om15", .15), ("om50", .5), ("eds", 1.)): lib.DIST[k] = FlatLambdaCDM(H0=100, Om0=om).comoving_distance(lib._z).value
lib.DIST["hub"] = 2997.92458*lib._z
RC, RD = np.arange(16, 113, 4.), np.arange(40, 311, 10.); D4 = json.load(open(f"{P}/results/exchange_data/LRG_NGC.json"))["intervals"]
IV = dict(dl={i: tuple(v) for i, v in D4["dl"].items()}, com={i: tuple(D4["com"][i]) for i in ("C1", "C2", "C3", "K3")}); RAD = dict(dl=RD, com=RC)
def scale(sp, z=.66): h = np.array([z-.001, z+.001]); return float((np.diff(lib.z2d(h, sp)**3)/np.diff(lib.z2d(h, "com")**3))[0]**(1/3))
for k in ("om15", "om50", "eds", "hub"): RAD[k] = RC*scale(k); IV[k] = {i: (a*scale(k), b*scale(k)) for i, (a, b) in IV["com"].items()}
V = dict(S=X.S0, Sc=X.swap(X.S0, sp="com"), FR=X.swap(X.S0, sp="com", norm="nz"), H=X.H0)
def inside(ra, de, z, b, z0, z1): return (ra >= b[0]) & (ra < b[1]) & (de >= b[2]) & (de < b[3]) & (z > z0) & (z < z1)
def spread(c):
    """Procedure S: relative scatter over spheres, and over eight equal pieces in RA with every sphere inside its piece (their Figs. 5 and 8)."""
    r = np.array([50, 100, 200, 300.]); d = lib.z2d(c.z, "dl"); x = c.u*d[:, None]; ra, de = lib.radec(c.u); lim = lib.z2d(np.array([.4, .8]), "dl"); e = lib.edge_distance(ra, de, d, R25, *lim)
    j = np.flatnonzero(e >= 50); j = j if len(j) < 30000 else np.sort(c.rng.choice(j, 30000, replace=False)); big = np.flatnonzero(e >= 300); j = np.unique(np.r_[j, big]); n = (lib.count(x[j], x, r, rlim=e[j])-1)/r**3; ok = e[j][:, None] >= r
    s = [float(n[ok[:, i], i].std()/n[ok[:, i], i].mean()) for i in range(4)]; q = []
    for k in range(8):
        b = (127+12.25*k, 127+12.25*(k+1), -7., 3.); m = inside(ra, de, c.z, b, .4, .8); ee = lib.edge_distance(ra[m], de[m], d[m], b, *lim); t = (lib.count(x[m], x[m], r, rlim=ee)-1)/r**3; o = ee[:, None] >= r
        with np.errstate(all="ignore"): q.append(np.where(o, t, 0).sum(0)/o.sum(0))
    q = np.array(q); return s, [float(q[:, i].std(ddof=1)/q[:, i].mean()) for i in range(4)]
def measure(cap, G, R, n_any=None, n_full=None, rng=None, log=False):
    """G = (u, z, W, F), R = (u, z, w, F) of the whole cap."""
    out = {}; ra, de = lib.radec(G[0]); rra, rde = lib.radec(R[0]); t = time.time()
    for name, (c0, b, z0, z1) in REG.items():
        if c0 != cap: continue
        k, q = inside(ra, de, G[1], b, z0, z1), np.flatnonzero(inside(rra, rde, R[1], b, z0, z1)); q = rng.choice(q, 10*k.sum(), replace=False) if len(q) > 10*k.sum() else q
        pa = np.clip(((ra[k]-b[0])/(b[1]-b[0])*20).astype(int), 0, 19); c = X.Catalogue(*[a[k] for a in G], dict(nz=(R[0][q], R[1][q], R[2][q], np.ones(len(q)), R[3][q])), pa, z0, z1, b, RAD, n_any=n_any, n_full=n_full, rng=rng)
        for m, v in V.items(): g = X.gammas(c.run(v), IV[v.split("/")[0]]); out[f"{name}|{m}"] = g
        if name == "base":
            for sp in ("om15", "om50", "eds", "hub"):
                for m, v in (("Sc", V["Sc"]), ("H", V["H"])): out[f"distance {sp}|{m}"] = X.gammas(c.run(X.swap(v, sp=sp)), IV[sp])
            out["spread"] = spread(c)
        out[f"{name}|N"] = int(k.sum()); out[f"{name}|full300"] = int((lib.edge_distance(ra[k], de[k], lib.z2d(G[1][k], "dl"), b, *lib.z2d(np.array([z0, z1]), "dl")) >= 299.9).sum()); del c
        if log: print("%-20s N %7d " % (name, k.sum()), {m: {i: "%.3f+-%.3f" % g for i, g in out[f"{name}|{m}"].items()} for m in V}, "%.0f s" % (time.time()-t), flush=True)
    return out
def clean(x): return {k: clean(v) for k, v in x.items()} if isinstance(x, dict) else [clean(v) for v in x] if isinstance(x, (list, tuple)) else None if isinstance(x, float) and not np.isfinite(x) else x
if __name__ == "__main__" and mode == "data":
    res = dict(note="slopes [gamma, jackknife error over 20 strips in RA of the region]; J1-J3 for S (d_L), C1-C3, K3 for the comoving ones; full300 = galaxies whose 300 Mpc sphere fits", regions={n: dict(cap=c, box=b, z=[z0, z1]) for n, (c, b, z0, z1) in REG.items()}, intervals=IV)
    for cap in ("NGC", "SGC"):
        def load(d):
            ra, de, z, W, F = [np.load(f"{P}/data/desi/v1.5/LRG_{cap}_{d}/{c}.npy").astype(float) for c in ("RA", "DEC", "Z", "WEIGHT", "WEIGHT_FKP")]; k = (z > .4) & (z < .8) & (W > 0); a, e = np.radians(ra[k]+(180 if cap == "SGC" else 0)), np.radians(de[k])
            return np.c_[np.cos(e)*np.cos(a), np.cos(e)*np.sin(a), np.sin(e)], z[k], W[k], F[k]
        G, R = load("dat"), load("ran0"); print(cap, len(G[1]), flush=True); res.update(measure(cap, G, R, rng=np.random.default_rng(51), log=True))
    json.dump(clean(res), open(f"{P}/results/vary_data.json", "w"), indent=1); print({k: v for k, v in res.items() if k.startswith("distance") or k == "spread"})
elif __name__ == "__main__":
    cap, first, last = sys.argv[3], int(sys.argv[4]), int(sys.argv[5]); s = "LRG_"+cap; out = f"{P}/results/mocks_vary/{cap}"; os.makedirs(out, exist_ok=True); todo = [i for i in range(first, last) if not os.path.exists(f"{out}/{i:04d}.npz")]
    if not todo: sys.exit()
    S = lib.survey(P, s, "com", 5., 200.); lam = S.lam.astype(float); LN = lib.Lognormal(S.shape, S.cell, lib.Xi(S.cell/2), json.load(open(f"{P}/results/amplitude.json"))["LRG_NGC"]["A"]); pool = None; turn = np.array([-1, -1, 1.]) if cap == "SGC" else 1.
    for seed in todo:
        t0 = time.time(); sd = [seed, 2, len(s)] if cap == "NGC" else [seed, 2, len(s), 5]; rng = np.random.default_rng(sd+[19]); g = S.points(lam*LN.draw(sd).ravel()[S.idx], sd)
        if pool is None or pool[0] != seed//10: pool = (seed//10, S.points(lam*10.6, [seed//10, 2, 777]))
        zs = rng.choice(g["z"], len(pool[1]["z"])); Fk = lambda z, u: 1/(1+1e4*lib.nbar(S, z, u)); one = lambda z: np.ones(len(z)); t1 = time.time()
        M = measure(cap, (g["u"]*turn, g["z"], one(g["z"]), Fk(g["z"], g["u"])), (pool[1]["u"]*turn, zs, one(zs), Fk(zs, pool[1]["u"])), 10000, 30000, rng)
        A = {k: np.array(list(v.values()) if isinstance(v, dict) else v, float) for k, v in M.items()}; np.savez(f"{out}/{seed:04d}.tmp.npz", **A); os.replace(f"{out}/{seed:04d}.tmp.npz", f"{out}/{seed:04d}.npz"); print(cap, seed, len(g["z"]), "make %.0f count %.0f s" % (t1-t0, time.time()-t1), flush=True)
