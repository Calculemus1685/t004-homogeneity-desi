"""Homogeneity scale from our own procedure-H tables, by Howlett et al.'s spline fit and their EZmock covariance (recipe checked in check_h_fit.py).
Usage: fit_howlett_data.py PROJECT_DIR OUT.json      reads results/data_howlett/BIN_CAP[_seedN].json"""
import glob, json, os, sys; P, out = sys.argv[1:3]
import numpy as np
from scipy.interpolate import BSpline, CubicSpline, PPoly
SPEC = dict(BGS=(48, 160, 1.39), LRG1=(44, 160, 1.15), LRG2=(44, 160, 1.15), LRG3=(40, 160, 1.22))
PRINT = dict(BGS_NGC=(136.2, 6.6, 6.4), BGS_SGC=(126.7, 12.3, 14.3), LRG1_NGC=(131.9, 4.3, 8.2), LRG1_SGC=(136.4, 4.2, 3.4), LRG2_NGC=(134.2, 5.1, 6.3), LRG2_SGC=(141.8, 5.8, 5.9), LRG3_NGC=(132.5, 3.1, 2.4), LRG3_SGC=(131.9, 6.5, 6.7))
def D2(r, N): m = (r[1:]+r[:-1])/2; return m, 3+CubicSpline(np.log(r), np.log(N)).derivative()(np.log(m))
def gam(r, N, a, b): f = CubicSpline(np.log(r), np.log(N)); return float(-(f(np.log(b))-f(np.log(a)))/np.log(b/a))
res = {}
for f in sorted(glob.glob(f"{P}/results/data_howlett/*_[NS]GC*.json")):
    if "thin" in f or "_sub" in f: continue
    tag = os.path.basename(f)[:-5]; b, cap = tag.split("_")[:2]; d = json.load(open(f)); r = np.array(d["r"]); lo, hi, cf = SPEC[b]; z = np.load(f"{P}/data/howlett/{b}_msc.npz")
    ez = np.array([D2(z[n][::8, 0], z[n][::8, 1])[1] for n in z.files if "EZmock" in n and f"_{cap}_mock" in n]); me = (z[z.files[0]][::8, 0][1:]+z[z.files[0]][::8, 0][:-1])/2; km = (me > lo) & (me < hi); x = me[km]; n, p = len(ez), len(x)
    inv = np.linalg.inv(np.cov(ez[:, km], rowvar=False))*(1-(1+p)/(n-1)); A = 2/((n-p-1)*(n-p-4)); B = A*(n-p-2)/2; kn = np.r_[[x[0]]*3, np.linspace(x[0], x[-1], p//3)[1:-1], [x[-1]]*3]; q = len(kn)-4
    inv /= cf*(1+B*(p-q))/(1+A+B*(1+q)); X = np.array([BSpline(kn, np.eye(q)[i], 3)(x) for i in range(q)]).T
    def fit(N):
        m, y = D2(r, np.array(N)); y = y[(m > lo) & (m < hi)]; c = np.linalg.solve(X.T@inv@X, X.T@inv@y); pp = PPoly.from_spline((kn, c, 3)); pp.c[-1] -= 2.97; ro = pp.roots(extrapolate=False); ro = np.sort(ro[np.isreal(ro)].real)
        return (float(ro[0]) if len(ro) else None), float((y-X@c)@inv@(y-X@c)), p-q
    a, h = fit(d["N"]), fit(d["N_published"]); o, u, l = PRINT[f"{b}_{cap}"]; g = {i: [gam(r, np.array(d[k]), *v) for k in ("N", "N_published", "N_without_centre")] for i, v in dict(K1=(20, 50), K2=(50, 80), K3=(80, 110), K4=(110, 150)).items()}
    res[tag] = dict(R_H=a[0], chi2=a[1], dof=a[2], R_H_from_published_table=h[0], chi2_published_table=h[1], printed=[o, u, l], within_1_sigma=bool(a[0] is not None and -l <= a[0]-o <= u), max_abs_dN_40_160=d["max_abs_diff_40_160"], N_ok=d["max_abs_diff_40_160"] <= .003, gamma_ours_published_nocentre=g, randoms_per_galaxy=d["n_ran"]/d["n_gal"])
    print("%-9s R_H %s (their table %s, printed %.1f +%.1f -%.1f) chi2 %.1f (%.1f)/%d  max|dN| %.4f  randoms/galaxy %.1f" % (tag, a[0] and round(a[0], 1), h[0] and round(h[0], 1), o, u, l, a[1], h[1], a[2], d["max_abs_diff_40_160"], d["n_ran"]/d["n_gal"]), {i: np.round(v, 3).tolist() for i, v in g.items()})
json.dump(res, open(out, "w"), indent=1)
