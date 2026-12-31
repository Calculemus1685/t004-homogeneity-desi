"""Procedure S on the DESI galaxies, as published (METHOD section 2): v1.2, region R25, d_L in Mpc, full spheres, count/volume, centre excluded,
no weights, plain mean. BGS volume-limited samples VL2-VL5; LRG 0.4 < z < 0.8: the even rows of the file, which are
the authors' galaxies, and for comparison odd rows, random halves and all.
Compared with the digitised Fig. 4c (density) and Fig. 9a (centres). Usage: measure_slb.py PROJECT_DIR OUT.json [NHALVES]"""
import json, os, sys, time; P, out = os.path.abspath(sys.argv[1]), sys.argv[2]; NH = int(sys.argv[3]) if len(sys.argv) > 3 else 20
sys.path.insert(0, f"{P}/code")
import numpy as np, lib
R1 = np.array([1., 1.5, 2, 3, 4, 5, 7, 10, 15, 20]); R2 = np.r_[np.arange(20, 100, 5.), np.arange(100, 391, 10.), 395, 400]
SPEC = dict(VL2=(450, -19), VL3=(680, -20), VL4=(1010, -21), VL5=(1460, -22)); J = dict(J1=(50, 100), J2=(100, 200), J3=(200, 300), wide=(100, 360), small=(10, 50), decade=(1, 10))
D = json.load(open(f"{P}/results/slb_digitised.json")); L = lambda s, c: np.load(f"{P}/data/desi/v1.2/{s}/{c}.npy").astype(float)
fig = lambda f, s, r: np.where(np.asarray(r) < D[f]["curves"][s]["x"][-1], np.exp(np.interp(np.log(r), np.log(D[f]["curves"][s]["x"]), np.log(D[f]["curves"][s]["y"]))), np.nan)
def cat(s):
    ra, de, z = L(s, "RA"), L(s, "DEC"), L(s, "Z"); k = (ra >= 127) & (ra < 225) & (de >= -7) & (de < 3)
    return ra[k], de[k], z[k], k
def run(ra, de, dl, d0, d1):
    """n(r) and centres for one sample; R1 and R2 are counted separately because the counter needs evenly resolved radii."""
    u = np.c_[np.cos(np.radians(de))*np.cos(np.radians(ra)), np.cos(np.radians(de))*np.sin(np.radians(ra)), np.sin(np.radians(de))]*dl[:, None]
    e = lib.edge_distance(ra, de, dl, lib.R25, d0, d1); a, ca = lib.full_spheres(u, e, R1); r2 = R2[R2 < e.max()]; b, cb = lib.full_spheres(u, e, r2)
    return np.r_[R1, r2[1:]], np.r_[a, b[1:]], np.r_[ca, cb[1:]]
def report(s, r, n, c):
    k = r >= 1; pn, pc = fig("fig4c", s, r), fig("fig9a", s, r)
    sl = lambda y, a, b: lib.slope(r, y, a, b) if r[-1] >= b and np.isfinite(y[r <= b]).all() else None
    return dict(r=r.tolist(), n=n.tolist(), centres=c.tolist(), fig_n=[float(x) if np.isfinite(x) else None for x in pn], fig_centres=[float(x) if np.isfinite(x) else None for x in pc],
                slope={i: [sl(n, *v), sl(pn, *v)] for i, v in J.items()})
res = dict(note="slope = [ours, digitised figure]; gamma = -dln n/dln r; d_L Mpc", samples={}); t = time.time()
ra, de, z, k = cat("BGS_BRIGHT_NGC_dat"); dl = lib.z2d(z, "dl"); f = L("BGS_BRIGHT_NGC_dat", "flux_r_dered")[k]; M = 22.5-2.5*np.log10(f)-5*np.log10(dl*1e5)-2.5*z
for s, (dm, ml) in SPEC.items():
    m = (dl < dm) & (M < ml); r, n, c = run(ra[m], de[m], dl[m], 0., dm); res["samples"][s] = dict(N=int(m.sum()), **report(s, r, n, c)); print(s, m.sum(), "%.0f s" % (time.time()-t), flush=True)
# LRG: the authors' galaxies are the even rows of the v1.2 file (identify_lrg_half.py). Radii = marker positions of Fig. 4c.
ra, de, z, k = cat("LRG_NGC_dat"); row = np.flatnonzero(k); m = (z > .4) & (z < .8); ra, de, dl, row = ra[m], de[m], lib.z2d(z[m], "dl"), row[m]; d0, d1 = lib.z2d(np.array([.4, .8]), "dl")
MK = json.load(open(f"{P}/results/slb_lrg_markers.json")); rm, nm = np.array(MK["fig4c"]["r"]), np.array(MK["fig4c"]["y"]); cm = np.array(MK["fig9a"]["y"])
def lrg(h):                                      # split at 20: the counter sorts centres into cells of half the largest radius, too many if that is small
    u = np.c_[np.cos(np.radians(de))*np.cos(np.radians(ra)), np.cos(np.radians(de))*np.sin(np.radians(ra)), np.sin(np.radians(de))]*dl[:, None]; e = lib.edge_distance(ra, de, dl, lib.R25, d0, d1); n, c = [], []
    for q in (rm[rm < 20], rm[rm >= 20]): a, b = lib.full_spheres(u[h], e[h], q); n.append(a); c.append(b)
    return np.concatenate(n), np.concatenate(c)
def slopes(y): return {i: lib.slope(rm, y, *v) for i, v in J.items()}
S = {}; 
for nme, h in dict(even=row % 2 == 0, odd=row % 2 == 1, all=np.ones(len(row), bool)).items(): n, c = lrg(h); S[nme] = dict(N=int(h.sum()), n=[None if not np.isfinite(x) else float(x) for x in n], centres=c.tolist(), slope=slopes(n)); print("LRG", nme, h.sum(), "%.0f s" % (time.time()-t), flush=True)
Y = np.array([lrg(np.random.default_rng([4, i]).random(len(row)) < .5)[0] for i in range(NH)]); sl = [slopes(y) for y in Y]
S["random"] = dict(halves=NH, n_mean=np.nanmean(Y[:, :-1], 0).tolist(), slope_mean={i: float(np.mean([q[i] for q in sl])) for i in J}, slope_std={i: float(np.std([q[i] for q in sl], ddof=1)) for i in J})
# which limits do the published spheres respect? centres with and without the RA planes and the inner distance limit (A7)
h = row % 2 == 0; far = 1e9; box = dict(all_limits=(lib.R25, d0, d1), no_RA_planes=((-far, far, -7., 3.), d0, d1), no_inner_limit=(lib.R25, -far, d1), no_outer_limit=(lib.R25, d0, far)); S["centres_by_limits"] = {}
for nme, (bx, a, b) in box.items():
    if nme == "no_RA_planes": dd = dl[h]; f = lambda t: dd*np.sin(np.radians(t)); e = np.minimum.reduce([f(de[h]+7), f(3-de[h]), dd-a, b-dd])
    else: e = lib.edge_distance(ra[h], de[h], dl[h], bx, a, b)
    S["centres_by_limits"][nme] = [int((e >= x).sum()) for x in rm]
k = (rm >= 20) & (rm <= 300); ev = np.array([np.nan if x is None else x for x in S["even"]["n"]]); q = ev/nm
S["check"] = dict(rule="METHOD section 6: n(r) within 5% for 20-300, slope within 0.05 in J1-J3", figure_slope=slopes(nm), max_deviation_20_300=float(np.abs(q[k]-1).max()), max_deviation_1p5_20=float(np.abs(q[(rm > 1.5) & (rm < 20)]-1).max()), mean_ratio_20_300=float(q[k].mean()),
    slope_difference={i: S["even"]["slope"][i]-slopes(nm)[i] for i in J}, max_deviation_20_300_random=float(np.abs(np.nanmean(Y, 0)[k]/nm[k]-1).max()))
S["check"]["passed"] = bool(S["check"]["max_deviation_20_300"] <= .05 and all(abs(S["check"]["slope_difference"][i]) <= .05 for i in ("J1", "J2", "J3"))); res["LRG"] = dict(r=rm.tolist(), fig_n=nm.tolist(), fig_centres=cm.tolist(), **S)
def clean(x): return {i: clean(v) for i, v in x.items()} if isinstance(x, dict) else [clean(v) for v in x] if isinstance(x, list) else None if isinstance(x, float) and not np.isfinite(x) else x
json.dump(clean(res), open(out, "w"), indent=1); print("%.0f s" % (time.time()-t))
for s, d in res["samples"].items():
    print("\n"+s, d["N"], {i: [None if x is None else round(x, 3) for x in v] for i, v in d["slope"].items()})
    for i, x in enumerate(d["r"]):
        if d["fig_n"][i]: print("%6g n %.4g fig %.4g ratio %.3f | C %d fig %.0f" % (x, d["n"][i], d["fig_n"][i], d["n"][i]/d["fig_n"][i], d["centres"][i], d["fig_centres"][i] or 0))
print("\nLRG   r | n even rows, figure, ratio | centres even rows, figure | ratio of random halves")
for i, r in enumerate(rm):
    if r > 1: print("%6.1f | %.4g %.4g %.3f | %d %.0f | %.3f" % (r, ev[i], nm[i], q[i], S["even"]["centres"][i], cm[i], np.nanmean(Y[:, i])/nm[i]))
print(json.dumps(S["check"], indent=1)); print({i: S[i]["slope"] for i in ("even", "odd", "all")}); print(S["random"]["slope_mean"], S["random"]["slope_std"])
print("centres / figure:"); [print("%6.1f" % rm[i], cm[i].round(), {n: round(c[i]/cm[i], 3) for n, c in S["centres_by_limits"].items()}) for i in range(len(rm)) if 60 < rm[i] < 340]
print("slopes 1-10:", {s: d["slope"]["decade"] for s, d in res["samples"].items()})
