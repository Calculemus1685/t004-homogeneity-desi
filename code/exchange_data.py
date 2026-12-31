"""Phase 4 on DESI galaxies. Usage: exchange_data.py PROJECT_DIR PART      PART = LRG_NGC | VL5_R25 | BGS215_NGC | chain_r25 | chain_cap; writes results/exchange_data/PART.json (parts are independent)
Samples: LRG_NGC (0.4-0.8 in R25, all galaxies of v1.5), VL5_R25 (S's sample, v1.2), BGS215_NGC (H's sample, in R25): all variants.
Then the sample steps one at a time for LRG: every second row, catalogue version, redshift bins, whole cap."""
import json, os, sys, time; P, part = os.path.abspath(sys.argv[1]), sys.argv[2]; out = f"{P}/results/exchange_data/{part}.json"; os.makedirs(os.path.dirname(out), exist_ok=True); sys.path.insert(0, f"{P}/code")
import numpy as np, lib, healpy as hp, exchange as X
L = lambda v, d, c: np.load(f"{P}/data/desi/{v}/{d}/{c}.npy"); t0 = time.time()
def vec(ra, de): a, e = np.radians(ra.astype(float)), np.radians(de.astype(float)); return np.c_[np.cos(e)*np.cos(a), np.cos(e)*np.sin(a), np.sin(e)]
in25 = lambda ra, de: (ra >= 127) & (ra < 225) & (de >= -7) & (de < 3)
def load(sample, v=None, r25=True, zr=None, even=False, seed=1):
    v = v or ("v1.2" if sample == "VL5_R25" else "v1.5"); rng = np.random.default_rng([4, seed]); vl5 = sample == "VL5_R25"; g = dict(LRG_NGC="LRG_NGC_dat", BGS215_NGC="BGS_BRIGHT-21.5_NGC_dat", VL5_R25="BGS_BRIGHT_NGC_dat")[sample]; q = dict(LRG_NGC="LRG_NGC_ran0", BGS215_NGC="BGS_BRIGHT-21.5_NGC_ran0", VL5_R25="BGS_BRIGHT_NGC_ran0")[sample]; pos = q.replace("-21.5", "")
    ra, de, z, W, F = [L(v, g, c).astype(float) for c in ("RA", "DEC", "Z", "WEIGHT", "WEIGHT_FKP")]; z0, z1 = zr or dict(LRG_NGC=(.4, .8), BGS215_NGC=(.1, .4), VL5_R25=(0., float(lib.d2z(1460., "dl"))))[sample]; k = (z > z0) & (z < z1)
    if vl5: k &= 22.5-2.5*np.log10(L(v, g, "flux_r_dered").astype(float))-5*np.log10(lib.z2d(np.maximum(z, 1e-4), "dl")*1e5)-2.5*z < -22; F = np.ones(len(z))
    if r25: k &= in25(ra, de)
    if even: k &= np.arange(len(z)) % 2 == 0
    ra, de, z, W, F = [a[k] for a in (ra, de, z, W, F)]; o = np.argsort(z); e = np.linspace(z0, z1, 41); c = np.maximum(np.histogram(z, e)[0], 1); mF = np.histogram(z, e, weights=F)[0]/c; Fz = lambda t: np.interp(t, (e[1:]+e[:-1])/2, mF)
    rr, rd, rz, rw, rf = [L("v1.5", d, c).astype(float) for d, c in ((pos, "RA"), (pos, "DEC"), (q, "Z"), (q, "WEIGHT"), (q, "WEIGHT_FKP"))] if not vl5 else [L("v1.5", d, c).astype(float) for d, c in ((pos, "RA"), (pos, "DEC"), (pos, "RA"), (pos, "WEIGHT"), (pos, "WEIGHT"))]
    k = (rw > 0) & (in25(rr, rd) if r25 else True); ur, rz, rw, rf = vec(rr[k], rd[k]), rz[k], rw[k], rf[k]; mx = 10*len(z); n = len(rw)
    def pick(j): return rng.choice(j, mx, replace=False) if len(j) > mx else j
    ran = {}
    if vl5: j = pick(np.arange(n)); zz = rng.choice(z, len(j)); ran["nz"] = ur[j], zz, rw[j], np.ones(len(j)), np.ones(len(j))
    else: j = pick(np.flatnonzero((rz > z0) & (rz < z1))); ran["nz"] = ur[j], rz[j], rw[j], np.ones(len(j)), rf[j]
    for nme, sp in (("uDL", "dl"), ("uCOM", "com")): j = pick(np.arange(n)); zz = X.uniform_z(len(j), z0, z1, sp, rng); ran[nme] = ur[j], zz, rw[j], np.ones(len(j)), Fz(zz)
    if r25: pa = X.ra_patches(ra)
    else: _, pa = np.unique(hp.ang2pix(8, ra, de, lonlat=True), return_inverse=True)
    return X.Catalogue(vec(ra, de), z, W, F, ran, pa, z0, z1, lib.R25 if r25 else None, X.RAD[sample])
def clean(x): return {str(i): clean(v) for i, v in x.items()} if isinstance(x, dict) else [clean(v) for v in x] if isinstance(x, (list, tuple, np.ndarray)) else None if isinstance(x, (float, np.floating)) and not np.isfinite(x) else x.item() if isinstance(x, np.generic) else x
def volume(c, sp): return 98*np.pi/180*(np.sin(np.radians(3))-np.sin(np.radians(-7)))/3*np.diff(lib.z2d(np.array([c.z0, c.z1]), sp)**3)[0]
def measure(c, V, iv):
    o = {}
    for v in V:
        R = c.run(v); sp = v.split("/")[0]; o[v] = dict(y=R["y"], centres=R["n"], naive_rel_error=R["naive"], gamma=X.gammas(R, iv[sp])); print("  %-28s" % v, {i: "%.3f+-%.3f" % g for i, g in o[v]["gamma"].items()}, "%.0f s" % (time.time()-t0), flush=True)
    return o
def setup(c, s):
    ra, de = lib.radec(c.u); e = lib.edge_distance(ra, de, lib.z2d(c.z, "dl"), lib.R25, *lib.z2d(np.array([c.z0, c.z1]), "dl")); f, zb = {}, {}
    for i, (a, b) in X.J.items():
        k = e >= np.sqrt(a*b); zb[i] = float(c.z[k].mean()) if k.sum() > 100 else float(c.z.mean()); f[i] = X.factor(zb[i])
    return f, zb, X.intervals(s, f)
NOTE = "gamma = [slope, jackknife error]; variants as in exchange.py"
if not part.startswith("chain"):
    c = load(part); f, zb, iv = setup(c, part); print(part, len(c.z), {n: len(q[1]) for n, q in c.ran.items()}, iv, flush=True)
    res = dict(note=NOTE, N=len(c.z), randoms={n: len(q[1]) for n, q in c.ran.items()}, r=c.radii, factor=f, zbar=zb, intervals=iv, volume_over_sphere={sp: volume(c, sp)/(4/3*np.pi*c.radii[sp]**3) for sp in ("dl", "com")}, variants=measure(c, X.variants(), iv))
else:
    iv = setup(load("LRG_NGC"), "LRG_NGC")[2]; res = dict(note=NOTE, intervals=iv, chain={})
    R = (("S, v1.2, even rows (as published)", dict(v="v1.2", even=True), X.S0), ("S, v1.2, all rows", dict(v="v1.2"), X.S0), ("S, v1.5, all rows", {}, X.S0), ("H, R25, one piece", {}, X.H0), ("H, R25, 0.4-0.6", dict(zr=(.4, .6)), X.H0), ("H, R25, 0.6-0.8", dict(zr=(.6, .8)), X.H0))
    C = (("H, whole cap, one piece", dict(r25=False), X.H0), ("H, whole cap, 0.4-0.6 (as published)", dict(r25=False, zr=(.4, .6)), X.H0), ("H, whole cap, 0.6-0.8 (as published)", dict(r25=False, zr=(.6, .8)), X.H0))
    for nme, kw, v in (R if part == "chain_r25" else C): print(nme, flush=True); c = load("LRG_NGC", **kw); res["chain"][nme] = dict(N=len(c.z), patches=c.np, **list(measure(c, [v], iv).values())[0]); del c
json.dump(clean(res), open(out, "w"), indent=1)
