"""Run H's least-squares B-spline fit on H's own released tables (no DESI data): does our reading of the recipe return the
printed R_H and chi2? Usage: check_h_fit.py PROJECT_DIR OUT.json"""
import json, sys
import numpy as np
from scipy.interpolate import BSpline, CubicSpline, PPoly
R, out = sys.argv[1:3]
SPEC = dict(BGS=(48, 160, 1.39), LRG1=(44, 160, 1.15), LRG2=(44, 160, 1.15), LRG3=(40, 160, 1.22))
PRINT = dict(BGS_NGC=(136.2, 6.6, 6.4, 17.0), BGS_SGC=(126.7, 12.3, 14.3, 14.4), LRG1_NGC=(131.9, 4.3, 8.2, 9.1), LRG1_SGC=(136.4, 4.2, 3.4, 29.8),
             LRG2_NGC=(134.2, 5.1, 6.3, 8.6), LRG2_SGC=(141.8, 5.8, 5.9, 17.7), LRG3_NGC=(132.5, 3.1, 2.4, 21.1), LRG3_SGC=(131.9, 6.5, 6.7, 13.8))
def D2(t):
    t = t[::8]; r, N = t[:, 0], t[:, 1]; m = (r[1:]+r[:-1])/2
    return m, 3+CubicSpline(np.log(r), np.log(N)).derivative()(np.log(m))
res = {}
for t, (lo, hi, cf) in SPEC.items():
    z = np.load(f"{R}/data/howlett/{t}_msc.npz"); key = {n.split("/")[-1]: n for n in z.files}
    for cap in ("NGC", "SGC"):
        r, d = D2(z[key[f"MSC_{t}_{cap}_data_weighted.txt"]])
        ez = np.array([D2(z[n])[1] for n in z.files if "EZmock" in n and f"_{cap}_mock" in n])
        k = (r > lo) & (r < hi); x, y = r[k], d[k]; n = len(ez); p = len(x)
        inv = np.linalg.inv(np.cov(ez[:, k], rowvar=False))*(1-(1+p)/(n-1))
        A = 2/((n-p-1)*(n-p-4)); B = A*(n-p-2)/2
        kn = np.r_[[x[0]]*3, np.linspace(x[0], x[-1], p//3)[1:-1], [x[-1]]*3]; q = len(kn)-4
        inv = inv/(cf*(1+B*(p-q))/(1+A+B*(1+q)))
        X = np.nan_to_num(BSpline.design_matrix(x, kn, 3).toarray()) if False else np.array([BSpline(kn, np.eye(q)[i], 3)(x) for i in range(q)]).T
        c = np.linalg.solve(X.T@inv@X, X.T@inv@y); chi2 = (y-X@c)@inv@(y-X@c)
        pp = PPoly.from_spline((kn, c, 3)); pp.c[-1] -= 2.97; ro = pp.roots(extrapolate=False); ro = np.sort(ro[np.isreal(ro)].real)
        pr = PRINT[f"{t}_{cap}"]; res[f"{t}_{cap}"] = dict(n_ez=n, R_H=float(ro[0]) if len(ro) else None, crossings=ro.tolist(), chi2=float(chi2), dof=p-q, printed=pr)
        print(t, cap, "EZ", n, "R_H", np.round(ro, 1), "chi2/dof %.1f/%d" % (chi2, p-q), "printed", pr)
json.dump(res, open(out, "w"), indent=1)
