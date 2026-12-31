"""Density against redshift of the samples used in phase 4, in comoving and in d_L volume; and a smooth fit for VL5 (whole northern cap, cubic in z).
Usage: radial_density.py PROJECT_DIR OUT.json"""
import json, os, sys; P, out = os.path.abspath(sys.argv[1]), sys.argv[2]; sys.path.insert(0, f"{P}/code")
import numpy as np, lib
L = lambda v, s, c: np.load(f"{P}/data/desi/{v}/{s}/{c}.npy").astype(float); res = {}
for nme, v, s, lim in (("VL5", "v1.2", "BGS_BRIGHT_NGC_dat", (.09, float(lib.d2z(1460., "dl")))), ("LRG", "v1.5", "LRG_NGC_dat", (.4, .8)), ("BGS-21.5", "v1.5", "BGS_BRIGHT-21.5_NGC_dat", (.1, .4))):
    z, ra, de = [L(v, s, c) for c in ("Z", "RA", "DEC")]; r25 = (ra >= 127) & (ra < 225) & (de >= -7) & (de < 3); k = (z > lim[0]) & (z < lim[1])
    if nme == "VL5": k &= 22.5-2.5*np.log10(L(v, s, "flux_r_dered"))-5*np.log10(lib.z2d(np.maximum(z, 1e-4), "dl")*1e5)-2.5*z < -22
    e = np.linspace(*lim, 13); m = (e[1:]+e[:-1])/2; q = dict(z=m.tolist())
    for reg, h in (("cap", k), ("R25", k & r25)):
        c = np.histogram(z[h], e)[0]; q[reg] = dict(N=int(c.sum()), counts=c.tolist())
        for sp in ("com", "dl"): n = c/np.diff(lib.z2d(e, sp)**3); q[reg]["n_"+sp] = (n/n.mean()).tolist(); q[reg]["last_over_first_"+sp] = float(n[-1]/n[0])
    if nme == "VL5": q["fit_com"] = np.polyfit(m, q["cap"]["n_com"], 3).tolist()
    res[nme] = q; print(nme, {r: {i: round(q[r][i], 3) for i in ("last_over_first_com", "last_over_first_dl")} for r in ("cap", "R25")})
json.dump(res, open(out, "w"), indent=1)
