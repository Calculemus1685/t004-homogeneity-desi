"""Phase 5: what the tests can and cannot see. LRG_NGC mocks, comoving, DESI footprint and selection. Usage: reach_mocks.py PROJECT_DIR CLASS[+CLASS...] FIRST LAST [DIRECTORY] (f classes may share one run) -> results/DIRECTORY/CLASS/SEED.npz (restartable); DIRECTORY is mocks_reach unless given
CLASS  L150 | L250 | L400   fractal gamma = 0.8 whose largest void has diameter 150, 250, 400 Mpc/h: two galaxies farther apart than that are uncorrelated
       f00                     no fractal at all, for false alarms
       f05 | f10 | f20 | f40   galaxies of a homogeneous clustered mock (class b, same fields as in phase 2), of which a fraction 0.05 ... 0.40 follow a fractal without upper scale (class c) instead
Measured: H on LRG1 and LRG2, whole cap, redshift-shuffled randoms (10000 centres; 3000 for L); S and Sc in the region R25; radial histogram."""
import json, os, sys, time; P, CL, first, last = os.path.abspath(sys.argv[1]), sys.argv[2].split('+'), int(sys.argv[3]), int(sys.argv[4]); sys.path.insert(0, f"{P}/code")
import numpy as np, lib, exchange as X
OUT = sys.argv[5] if len(sys.argv) > 5 else "mocks_reach"; path = lambda c, i: f"{P}/results/{OUT}/{c}/{i:04d}.npz"; [os.makedirs(os.path.dirname(path(c, 0)), exist_ok=True) for c in CL]; todo = [i for i in range(first, last) if not all(os.path.exists(path(c, i)) for c in CL)]
if not todo: sys.exit()
S = lib.survey(P, "LRG_NGC", "com", 5., 200.); lam = S.lam.astype(float); mix = CL[0][0] == "f"; assert mix or len(CL) == 1; pool = None; tot0 = lam.sum(); R_H = np.arange(20, 169, 4.); RD, RC = np.arange(40, 311, 10.), np.arange(16, 113, 4.)
if mix: LN = lib.Lognormal(S.shape, S.cell, lib.Xi(S.cell/2), json.load(open(f"{P}/results/amplitude.json"))["LRG_NGC"]["A"])
for seed in todo:
    rd = 0
    while True:
        F = lam*lib.fractal(S.shape, S.org, S.cell, S.cell, 1e4 if mix else float(CL[0][1:])/2, [seed, 3 if mix else 6, 7, rd]).ravel()[S.idx]; t = F.sum()
        if t > 0: break
        rd += 1
    F *= tot0/t; HOM = lam*LN.draw([seed, 2, 7]).ravel()[S.idx] if mix else None
    if pool is None or pool[0] != seed//10: pool = (seed//10, S.points(lam*10.6, [seed//10, 2, 777]))
    for cls in CL:
        if os.path.exists(path(cls, seed)): continue
        t0 = time.time(); val = float(cls[1:])/(100 if mix else 1); rng = np.random.default_rng([seed, 31, len(cls), int(100*val)]); g = S.points((1-val)*HOM+val*F if mix else F, [seed, 41, int(100*val)])
        q = pool[1]; zs = rng.choice(g["z"], len(q["z"])); xc = g["u"]*lib.z2d(g["z"], "com")[:, None]; w = 1/(1+1e4*lib.nbar(S, g["z"], g["u"])); R = dict(N=len(w), redraws=rd, r_H=R_H, hist=np.histogram(g["z"], 20, (.4, .8))[0]); t1 = time.time()
        for b, z0, z1 in (("LRG1", .4, .6), ("LRG2", .6, .8)):
            m = (g["z"] > z0) & (g["z"] < z1); j = np.flatnonzero((zs > z0) & (zs < z1)); mx = 10*int(m.sum()); j = rng.choice(j, mx, replace=False) if len(j) > mx else j
            R["H_"+b], R["H0_"+b] = lib.random_corrected(xc[m], w[m], q["u"][j]*lib.z2d(zs[j], "com")[:, None], 1/(1+1e4*lib.nbar(S, zs[j], q["u"][j])), R_H, 10000 if mix else 3000, rng)
        ra, de = lib.radec(g["u"]); b = lib.R25; k = np.flatnonzero((ra > b[0]) & (ra < b[1]) & (de > b[2]) & (de < b[3])); R["N25"] = len(k)
        for n, sp, r in (("S", "dl", RD), ("Sc", "com", RC)):
            d = lib.z2d(g["z"][k], sp); e = lib.edge_distance(ra[k], de[k], d, b, *lib.z2d(np.array([.4, .8]), sp)); R[n], R[n+"_nc"] = lib.full_spheres(g["u"][k]*d[:, None], e, r, cap=30000, rng=rng) if len(k) > 100 else (np.full(len(r), np.nan),)*2
        f = path(cls, seed); np.savez(f[:-4]+".tmp.npz", **R); os.replace(f[:-4]+".tmp.npz", f); print(cls, seed, R["N"], "make %.0f count %.0f s" % (t1-t0, time.time()-t1), flush=True)
