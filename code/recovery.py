"""Up to which radius does each estimator recover the known truth of each mock class? Rules: METHOD section 6, fixed before any mock existed.
Usage: recovery.py PROJECT_DIR OUT.json OUT.md      reads results/mocks/*/*.npz, results/amplitude.json; no DESI galaxy positions"""
import glob, json, os, sys; P, out, md = sys.argv[1:4]; sys.path.insert(0, f"{P}/code")
import numpy as np, lib
from scipy.interpolate import BSpline, CubicSpline, PPoly
from lib import slope
J = dict(J1=(50, 100), J2=(100, 200), J3=(200, 300)); K = dict(K1=(20, 50), K2=(50, 80), K3=(80, 110), K4=(110, 150)); TOL = dict(a=.05, b=.05, c=.2, cL=.2, cLv=.2)
AMP = json.load(open(f"{P}/results/amplitude.json")); CELL = dict(LRG_NGC=5., BGS215_NGC=4., VL5_R25=3.); ZR = dict(LRG_NGC=(.4, .8), VL5_R25=(.01, .28437381663911576))
EZ = dict(BGS=(48, 160, 1.39), LRG1=(44, 160, 1.15), LRG2=(44, 160, 1.15))
def fitter(b):
    """Howlett et al.'s spline fit (recipe checked in check_h_fit.py): D2 at midpoints -> crossings of 2.97."""
    lo, hi, cf = EZ[b]; z = np.load(f"{P}/data/howlett/{b}_msc.npz")
    def D2(r, N): m = (r[1:]+r[:-1])/2; return m, 3+CubicSpline(np.log(r), np.log(N)).derivative()(np.log(m))
    ez = np.array([D2(z[n][::8, 0], z[n][::8, 1])[1] for n in z.files if "EZmock" in n and "_NGC_mock" in n]); r0 = np.load(glob.glob(f"{P}/results/mocks/*/0000.npz")[0])["r_H"]
    me = D2(z[z.files[0]][::8, 0], np.ones(len(z[z.files[0]][::8, 0])))[0]; k = (me > lo) & (me < hi); x = me[k]; n, p = len(ez), len(x)
    inv = np.linalg.inv(np.cov(ez[:, k], rowvar=False))*(1-(1+p)/(n-1)); kn = np.r_[[x[0]]*3, np.linspace(x[0], x[-1], p//3)[1:-1], [x[-1]]*3]; q = len(kn)-4
    X = np.array([BSpline(kn, np.eye(q)[i], 3)(x) for i in range(q)]).T; H = np.linalg.solve(X.T@inv@X, X.T@inv)
    def f(r, N):
        m, d = D2(r, N); y = d[(m > lo) & (m < hi)]; pp = PPoly.from_spline((kn, H@y, 3)); pp.c[-1] -= 2.97; ro = pp.roots(extrapolate=False); ro = np.sort(ro[np.isreal(ro)].real)
        ro = ro[(ro >= x[0]) & (ro <= x[-1])]
        return float(x[0]) if X[0]@(H@y) >= 2.97 else (float(ro[0]) if len(ro) else np.inf)   # value of the fitted curve at the first radius
    return f
def zbar(sample, r):
    """Mean redshift of the centres that admit a full d_L sphere of radius r in R25, for comoving-uniform points."""
    rng = np.random.default_rng(1); m = 400000; z0, z1 = ZR[sample]; d0, d1 = lib.z2d(np.array([z0, z1]), "com"); d = (d0**3+rng.random(m)*(d1**3-d0**3))**(1/3); z = lib.d2z(d, "com")
    s = np.sin(np.radians([-7., 3.])); de = np.degrees(np.arcsin(s[0]+rng.random(m)*(s[1]-s[0]))); e = lib.edge_distance(127+98*rng.random(m), de, lib.z2d(z, "dl"), lib.R25, *lib.z2d(np.array([z0, z1]), "dl")); return float(z[e >= r].mean())
def truth(sample, cls, est, a, b):
    if cls == "a": return 0., None
    if cls != "b": return .8, None
    if sample not in TR: TR[sample] = lib.Xi(CELL[sample]/2)
    X = TR[sample]; A = AMP[sample]["A"]; q = 1.; z = None
    if est == "S":                                   # clustering is defined in comoving space: same volume, at the centres' mean redshift
        z = zbar(sample, np.sqrt(a*b)); e = np.array([z-.001, z+.001]); q = float((np.diff(lib.z2d(e, "com")**3)/np.diff(lib.z2d(e, "dl")**3))[0]**(1/3))
    r = np.linspace(a, b, 60)*q; return slope(r, 1+A*X.bar(r), r[0], r[-1]), dict(z=z, comoving_from=a*q, comoving_to=b*q)
TR = {}; res = dict(rules="METHOD section 6; an interval needs >= 40 usable mocks", intervals=dict(**J, **K), table=[], recovery=[], discrimination=[], crossings=[], counts={}); G = {}
for d in sorted(glob.glob(f"{P}/results/mocks/*_*")):
    if not os.path.isdir(d): continue
    sample, cls = os.path.basename(d).rsplit("_", 1); F = [dict(np.load(f)) for f in sorted(glob.glob(d+"/[0-9]*[0-9].npz"))]
    if not F: continue
    res["counts"][f"{sample}_{cls}"] = dict(mocks=len(F), redraws=int(sum(f["redraws"] for f in F)), N_median=float(np.median([f["N"] for f in F])), N25_median=float(np.median([f["N25"] for f in F])), **({"alive_voxels_2.5_50_97.5": np.percentile([f["alive"] for f in F], [2.5, 50, 97.5]).tolist()} if "alive" in F[0] else {}))
    for est in sorted({k for f in F for k in f if k in ("S", "FV", "FRk", "FRs") or k[:2] in ("Hk", "Hs")}):
        I = J if est == "S" else K; r = F[0]["r_S"] if est == "S" else F[0]["r_F"] if est[0] == "F" else F[0]["r_H"]
        Y = [f[est] for f in F if est in f]; r = r[:len(Y[0])]; Y = np.array(Y); ok_all = True; last = None; first_bad = None
        for i, (a, b) in I.items():
            if r[-1] < b: continue
            g = np.array([slope(r, y, a, b) for y in Y]); v = g[np.isfinite(g)]
            if len(v) < 40:                              # a 95% band needs at least 40 values; the chain ends here
                ok_all = False; first_bad = first_bad or f"{i}: only {len(v)} of {len(Y)} mocks usable"; continue
            t, info = truth(sample, cls, est, a, b); q = np.percentile(v, [2.5, 50, 97.5]); ok = abs(q[1]-t) <= TOL[cls]
            G[sample, est, i, cls] = v; e = dict(sample=sample, cls=cls, est=est, interval=i, r=[a, b], n=len(v), truth=t, median=q[1], lo=q[0], hi=q[2], bias=q[1]-t, median_err=float(1.2533*v.std(ddof=1)/np.sqrt(len(v))), tol=TOL[cls], ok=bool(ok)); e["borderline"] = bool(abs(abs(e["bias"])-e["tol"]) < 2*e["median_err"])
            if info: e["truth_at"] = info
            res["table"].append(e)
            if ok_all and ok: last = b
            else:
                ok_all = False; first_bad = first_bad or i
        res["recovery"].append(dict(sample=sample, cls=cls, est=est, recovers_to=last, first_failure=first_bad, unit="Mpc (d_L)" if est == "S" else "Mpc/h", intervals_ok=[e["interval"] for e in res["table"] if (e["sample"], e["cls"], e["est"]) == (sample, cls, est) and e["ok"]],
                                    n_median={f"{x:g}": float(np.nanmedian(y)) for x, y in zip(r, Y.T)}, n_lo={f"{x:g}": float(np.nanpercentile(y, 2.5)) if np.isfinite(y).any() else None for x, y in zip(r, Y.T)}, n_hi={f"{x:g}": float(np.nanpercentile(y, 97.5)) if np.isfinite(y).any() else None for x, y in zip(r, Y.T)}))
    for b in EZ:                                     # I1: does procedure H declare the class homogeneous?
        for est in ("Hs", "Hk", "Hs0"):
            y = [f[f"{est}_{b}"] for f in F if f"{est}_{b}" in f]
            y = [v for v in y if np.isfinite(v).all() and (v > 0).all()]
            if not y: continue
            TR["fit"+b] = TR.get("fit"+b) or fitter(b); fit = TR["fit"+b]; x = np.array([fit(F[0]["r_H"], v) for v in y])
            res["crossings"].append(dict(sample=sample, cls=cls, est=f"{est}_{b}", n=len(x), unusable=len(F)-len(y), fraction_below_160=float(np.mean(x < 160)), median=float(np.median(x)) if np.isfinite(np.median(x)) else None, p2_5=float(np.sort(x)[int(.025*len(x))]) if np.isfinite(np.sort(x)[int(.025*len(x))]) else None))
for (s, e, i, c), v in G.items():                    # r_disc: do the central 95% bands of (b) and a fractal class overlap?
    if c in ("c", "cL", "cLv") and (s, e, i, "b") in G:
        w = G[s, e, i, "b"]; lo, hi = np.percentile(v, 2.5), np.percentile(w, 97.5); res["discrimination"].append(dict(sample=s, est=e, interval=i, fractal=c, b_hi=float(hi), c_lo=float(lo), separated=bool(lo > hi), c_fraction_above_0_4=float(np.mean(v >= .4))))
res["r_disc"] = []
for s, e, c in sorted({(d["sample"], d["est"], d["fractal"]) for d in res["discrimination"]}):
    sep = {d["interval"]: d["separated"] for d in res["discrimination"] if (d["sample"], d["est"], d["fractal"]) == (s, e, c)}; ends = [res["intervals"][i][1] for i, v in sep.items() if v]
    res["r_disc"].append(dict(sample=s, est=e, fractal=c, r_disc=max(ends) if ends else None, unit="Mpc (d_L)" if e == "S" else "Mpc/h", not_separated=[i for i, v in sep.items() if not v], tested=list(sep)))
json.dump(res, open(out, "w"), indent=1)
L = ["# Recovery of the known truth, phase 2", "", "Generated by `code/recovery.py`. gamma = mean of -dln n/dln r. Mocks only; no statement about the data.", "", "| sample | class | estimator | interval | n | truth | median | 95% band | within tolerance |", "|---|---|---|---|---|---|---|---|---|"]
for e in res["table"]: L.append("| %s | %s | %s | %s %g-%g | %d | %.3f | %.3f | %.3f to %.3f | %s |" % (e["sample"], e["cls"], e["est"], e["interval"], *e["r"], e["n"], e["truth"], e["median"], e["lo"], e["hi"], ("yes" if e["ok"] else "**no**")+(" (borderline)" if e["borderline"] else "")))
L += ["", "Borderline: the median lies within two standard errors of the tolerance; more mocks could turn the verdict."]
L += ["", "## Recovers up to (every interval below must pass)", "", "| sample | class | estimator | up to | first failure | intervals passed |", "|---|---|---|---|---|---|"]
for e in res["recovery"]: L.append("| %s | %s | %s | %s | %s | %s |" % (e["sample"], e["cls"], e["est"], "nowhere" if e["recovers_to"] is None else "%g %s" % (e["recovers_to"], e["unit"]), e["first_failure"] or "none", " ".join(e["intervals_ok"]) or "none"))
L += ["", "## Bands of (b) and the fractals", "", "| sample | estimator | interval | fractal | (b) 97.5% | fractal 2.5% | separated | fractal mocks with gamma >= 0.4 |", "|---|---|---|---|---|---|---|---|"]
for e in res["discrimination"]: L.append("| %s | %s | %s | %s | %.3f | %.3f | %s | %.0f%% |" % (e["sample"], e["est"], e["interval"], e["fractal"], e["b_hi"], e["c_lo"], "yes" if e["separated"] else "**no**", 100*e["c_fraction_above_0_4"]))
L += ["", "## Largest discriminating radius: end of the last interval in which the bands of (b) and the fractal are separate", "", "| sample | estimator | fractal | r_disc | overlapping intervals | tested |", "|---|---|---|---|---|---|"]
for e in res["r_disc"]: L.append("| %s | %s | %s | %s | %s | %s |" % (e["sample"], e["est"], e["fractal"], "none" if e["r_disc"] is None else "%g %s" % (e["r_disc"], e["unit"]), " ".join(e["not_separated"]) or "none", " ".join(e["tested"])))
L += ["", "## Homogeneity scale by Howlett et al.'s fit (first radius with D2 = 2.97)", "", "| sample | class | estimator | n | crosses below 160 | median (Mpc/h) |", "|---|---|---|---|---|---|"]
for e in res["crossings"]: L.append("| %s | %s | %s | %d | %.0f%% | %s |" % (e["sample"], e["cls"], e["est"], e["n"], 100*e["fraction_below_160"], "no crossing" if e["median"] is None else "%.1f" % e["median"]))
open(md, "w").write("\n".join(L)+"\n"); print("\n".join(L))
