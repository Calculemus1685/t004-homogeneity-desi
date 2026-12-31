"""Phase 4 on the mocks of phase 2 (same seeds, therefore the same galaxies): every variant of exchange.py.
Usage: exchange_mocks.py PROJECT_DIR SAMPLE CLASS FIRST LAST [OUTDIR]      one .npz per mock, existing files are skipped
SAMPLE VL5z_R25: VL5_R25 with the measured radial density (results/radial_density.json) instead of a constant comoving one,
and in class b its own clustering amplitude (results/vl5_cap.json) instead of the one borrowed from BGS-21.5.
Keys: names (variants), Y_dl / Y_com are in one array per variant "y:VARIANT"; "g:VARIANT" = [interval][slope, jackknife error]; iv_dl, iv_com = interval names.
Centres: 10000 (a, b) or 3000 (fractals) for any sphere, 30000 for full spheres, as in phase 2 (A14)."""
import json, os, sys, time; P, sample, cls, first, last = os.path.abspath(sys.argv[1]), sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]); tagname = sample; sample = sample.replace("VL5z", "VL5"); sys.path.insert(0, f"{P}/code")
import numpy as np, healpy as hp, lib, exchange as X
out = f"{sys.argv[6] if len(sys.argv) > 6 else P+'/results/mocks_exchange'}/{tagname}_{cls}"; os.makedirs(out, exist_ok=True)
todo = [s for s in range(first, last) if not os.path.exists(f"{out}/{s:04d}.npz")]
if not todo: sys.exit()
CELL = dict(LRG_NGC=5., BGS215_NGC=4., VL5_R25=3.); P0 = dict(LRG_NGC=1e4, BGS215_NGC=7e3); KEY = dict(a=1, b=2, c=3, cL=4, cLv=5); dl = cls.startswith("cL"); f = 2.6 if dl else 1.
S = lib.survey(P, sample, "dl" if dl else "com", CELL[sample]*f, 200.*f, "flat" if cls == "cLv" else None); lam = S.lam.astype(float); pool = None
if tagname.startswith("VL5z"):                               # measured density of the sample against redshift instead of a constant one
    n0, n1, n2 = S.shape; i = S.idx.astype(np.int64); x = S.org+(np.c_[i//(n1*n2), (i % (n1*n2))//n2, i % n2]+.5)*S.cell; zv = lib.d2z(np.sqrt((x*x).sum(1)), S.sp); del x, i
    h = np.polyval(json.load(open(f"{P}/results/radial_density.json"))["VL5"]["fit_com"], np.maximum(zv, .09)); assert h.min() > 0; lam *= h*lam.sum()/(lam*h).sum()
if cls == "b": LN = lib.Lognormal(S.shape, S.cell, lib.Xi(S.cell/2), (json.load(open(f"{P}/results/vl5_cap.json"))["amplitude"]["A"] if tagname.startswith("VL5z") else json.load(open(f"{P}/results/amplitude.json"))[sample]["A"]))
D = json.load(open(f"{P}/results/exchange_data/{sample}.json"))["intervals"]; iv = {sp: {i: tuple(v) for i, v in D[sp].items()} for sp in D}; V = X.variants()
in25 = lambda ra, de: (ra > lib.R25[0]) & (ra < lib.R25[1]) & (de > lib.R25[2]) & (de < lib.R25[3])
for seed in todo:
    t0 = time.time(); sd = [seed, KEY[cls], len(sample)]; rng = np.random.default_rng(sd+[9]); rd = 0
    if cls == "a": g = S.points(lam, sd)                          # generation exactly as in run_mocks.py
    elif cls == "b": g = S.points(lam*LN.draw(sd).ravel()[S.idx], sd)
    else:
        while True:
            l = lam*lib.fractal(S.shape, S.org, S.cell, S.cell, 1e4*f, sd+[rd]).ravel()[S.idx]; tot = l.sum()
            if tot > 0:
                g = S.points(l*(S.N/tot/S.inside), sd)
                if len(g["z"]): break
            rd += 1
    if pool is None or pool[0] != seed//10: pool = (seed//10, S.points(lam*10.6, [seed//10, KEY[cls], 777])); pk = in25(*lib.radec(pool[1]["u"])); pu = pool[1]["u"][pk]; w0 = 1/np.maximum(S.map[hp.vec2pix(lib.NSIDE, *pu.T)], .2)
    zs = rng.choice(g["z"], len(pool[1]["z"]))[pk]; ra, de = lib.radec(g["u"]); k = in25(ra, de); n = int(k.sum()); t1 = time.time(); R = dict(N=len(ra), N25=n, names=np.array(V), iv_dl=np.array(list(iv["dl"])), iv_com=np.array(list(iv["com"])))
    if n > 100:
        F = (lambda z, u: 1/(1+P0[sample]*lib.nbar(S, z, u))) if sample in P0 else (lambda z, u: np.ones(len(z))); u, z = g["u"][k], g["z"][k]; one = np.ones(len(zs))
        ran = {nm: (pu, zz, one, w0, F(zz, pu)) for nm, zz in (("nz", zs), ("uDL", X.uniform_z(len(zs), S.z0, S.z1, "dl", rng)), ("uCOM", X.uniform_z(len(zs), S.z0, S.z1, "com", rng)))}
        c = X.Catalogue(u, z, np.ones(n), F(z, u), ran, X.ra_patches(ra[k]), S.z0, S.z1, lib.R25, X.RADM[sample], n_any=10000 if cls in "ab" else 3000, n_full=30000, rng=rng)
        for v in V:
            q = c.run(v); G = X.gammas(q, iv[v.split("/")[0]]); R["y:"+v] = q["y"]; R["g:"+v] = np.array(list(G.values()))
            if v == X.S0: R["naive"] = q["naive"]; R["centres"] = q["n"]
    np.savez(f"{out}/{seed:04d}.tmp.npz", **R); os.replace(f"{out}/{seed:04d}.tmp.npz", f"{out}/{seed:04d}.npz"); print(tagname, cls, seed, "N25", n, "make %.1f count %.1f s" % (t1-t0, time.time()-t1), flush=True)
