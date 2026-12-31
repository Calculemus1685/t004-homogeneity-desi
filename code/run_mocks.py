"""Mock catalogues with DESI footprint and selection, counted by every estimator.

Usage: run_mocks.py PROJECT_DIR SAMPLE CLASS FIRST LAST [--amp A] [--outdir DIR] [--ncen N]
SAMPLE LRG_NGC | BGS215_NGC | VL5_R25.   CLASS
  a    Poisson
  b    lognormal, xi = A x linear xi (A from results/amplitude.json)
  c    fractal gamma = 0.8 in comoving coordinates, times the selection
  cL   fractal gamma = 0.8 in luminosity-distance coordinates, times the selection (its expected n(z) is the catalogue's)
  cLv  the same without radial selection: the sample is volume-limited in d_L space, which is what procedure S assumes
One .npz per mock in results/mocks/SAMPLE_CLASS/SEED.npz; existing files are skipped. Estimators, all on the same mock:
  S    procedure S: half of the galaxies (LRG only), region R25, d_L in Mpc, full spheres, count/volume, centre excluded, plain mean
  FV   full spheres in R25, comoving, count/volume;   FRk, FRs   the same, count/random count, randoms with known selection / shuffled redshifts
  Hk_*, Hs_*   procedure H on the whole cap (known / shuffled);  suffix 0: the centre is not counted in its own sphere
"""
import argparse, json, os, sys, time
p = argparse.ArgumentParser(); p.add_argument("P"); p.add_argument("sample"); p.add_argument("cls"); p.add_argument("first", type=int); p.add_argument("last", type=int)
p.add_argument("--amp", type=float); p.add_argument("--outdir"); p.add_argument("--ncen", type=int, default=10000); p.add_argument("--only", default=""); a = p.parse_args()
P = os.path.abspath(a.P); sys.path.insert(0, f"{P}/code")
import numpy as np, lib
R_S = np.array([20, 30, 40, 50, 60, 75, 100, 125, 150, 175, 200, 225, 250, 275, 300, 325, 350, 375, 390.]); R_F = np.arange(20, 151, 10.); R_H = np.arange(20, 169, 4.)
CELL = dict(LRG_NGC=5., BGS215_NGC=4., VL5_R25=3.); BINS = dict(LRG_NGC=dict(LRG1=(.4, .6), LRG2=(.6, .8)), BGS215_NGC=dict(BGS=(.1, .4)), VL5_R25={}); P0 = dict(LRG_NGC=1e4, BGS215_NGC=7e3)
KEY = dict(a=1, b=2, c=3, cL=4, cLv=5); dl = a.cls.startswith("cL"); f = 2.6 if dl else 1.
S = lib.survey(P, a.sample, "dl" if dl else "com", CELL[a.sample]*f, 200.*f, "flat" if a.cls == "cLv" else None)
if a.cls == "b":
    A = a.amp or json.load(open(f"{P}/results/amplitude.json"))[a.sample]["A"]; LN = lib.Lognormal(S.shape, S.cell, lib.Xi(S.cell/2), A)
out = a.outdir or f"{P}/results/mocks/{a.sample}_{a.cls}"; os.makedirs(out, exist_ok=True); lam = S.lam.astype(float); pool = None
in25 = lambda ra, de: (ra > lib.R25[0]) & (ra < lib.R25[1]) & (de > lib.R25[2]) & (de < lib.R25[3])
for seed in range(a.first, a.last):
    fn = f"{out}/{seed:04d}.npz"
    if os.path.exists(fn): continue
    t0 = time.time(); sd = [seed, KEY[a.cls], len(a.sample)]; rng = np.random.default_rng(sd+[9]); R = dict(redraws=0)
    if a.cls == "a": g = S.points(lam, sd)
    elif a.cls == "b": g = S.points(lam*LN.draw(sd).ravel()[S.idx], sd)
    else:
        while True:
            l = lam*lib.fractal(S.shape, S.org, S.cell, S.cell, 1e4*f, sd+[R["redraws"]]).ravel()[S.idx]; tot = l.sum()
            if tot > 0:
                g = S.points(l*(S.N/tot/S.inside), sd)
                if len(g["z"]): break
            R["redraws"] += 1                                    # the survey is entirely inside voids (or only its edge voxels are not)
        R["alive"] = int((l > 0).sum())
    if pool is None or seed % 10 == 0 or pool[0] != seed//10:
        pool = (seed//10, S.points(lam*10.6, [seed//10, KEY[a.cls], 777])); pr, pd = lib.radec(pool[1]["u"])
    q = pool[1]; zs = rng.choice(g["z"], len(q["z"])); ra, de = lib.radec(g["u"]); R.update(N=len(ra), nz=np.histogram(g["z"], 20, (S.z0, S.z1))[0]); t1 = time.time()
    # ---- region R25
    k = in25(ra, de); h = k & (rng.random(len(k)) < .5) if a.sample == "LRG_NGC" else k; R["N25"] = int(k.sum()); R["N25_S"] = int(h.sum()); R["r_S"], R["r_F"] = R_S, R_F
    if a.sample != "BGS215_NGC":
        D = lib.z2d(g["z"], "dl"); e = lib.edge_distance(ra, de, D, lib.R25, *lib.z2d(np.array([S.z0, S.z1]), "dl"))
        rs = R_S if a.sample == "LRG_NGC" else R_S[R_S < 117]; x = g["u"]*D[:, None]; R["S"], R["S_nc"] = lib.full_spheres(x[h], e[h], rs) if h.sum() > 10 else (np.full(len(rs), np.nan),)*2
    d = lib.z2d(g["z"], "com"); xc = g["u"]*d[:, None]; e = lib.edge_distance(ra, de, d, lib.R25, *lib.z2d(np.array([S.z0, S.z1]), "com")); rf = R_F if a.sample != "VL5_R25" else R_F[R_F < 64]
    if a.sample == "BGS215_NGC": rf = R_F[R_F < 86]              # largest sphere inside R25 at z = 0.4
    pk = in25(pr, pd)
    if k.sum() > 10:
        (R["FV"], R["FRk"], R["FRs"]), R["F_nc"] = lib.full_spheres(xc[k], e[k], rf, ran=[None]+[q["u"][pk]*lib.z2d(zz[pk], "com")[:, None] for zz in (q["z"], zs)], cap=30000, rng=np.random.default_rng(sd))
    # ---- procedure H on the whole cap
    R["r_H"] = R_H; t2 = time.time()
    if BINS[a.sample]:
        w = 1/(1+P0[a.sample]*lib.nbar(S, g["z"], g["u"]))
    for b, (z0, z1) in BINS[a.sample].items():
        m = (g["z"] > z0) & (g["z"] < z1); R[f"N_{b}"] = int(m.sum())
        if m.sum() < 100: continue
        for n, zz in (("Hk", q["z"]), ("Hs", zs)):
            j = np.flatnonzero((zz > z0) & (zz < z1)); mx = 10*int(m.sum()); j = rng.choice(j, mx, replace=False) if len(j) > mx else j
            R[f"{n}_{b}"], R[f"{n}0_{b}"] = lib.random_corrected(xc[m], w[m], q["u"][j]*lib.z2d(zz[j], "com")[:, None], 1/(1+P0[a.sample]*lib.nbar(S, zz[j], q["u"][j])), R_H, a.ncen, rng)
            R[f"nr_{n}_{b}"] = len(j)
    np.savez(fn+".tmp.npz", **R); os.replace(fn+".tmp.npz", fn)
    print(a.sample, a.cls, seed, "N", R["N"], "N25", R["N25"], "make %.1f R25 %.1f H %.1f s" % (t1-t0, t2-t1, time.time()-t2), flush=True)
