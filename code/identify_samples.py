"""Which catalogue version and which cuts reproduce the galaxy counts printed in the two papers? Counting only.

Usage: identify_samples.py PROJECT_DIR OUT.json
"""
import json, os, sys
import numpy as np
from astropy.cosmology import FlatLambdaCDM
R, out = sys.argv[1:3]
c = FlatLambdaCDM(H0=70, Om0=0.3)
zg = np.linspace(0, 1.3, 13001); dcg = c.comoving_distance(zg).value
load = lambda v, n, *cs: [np.load(f"{R}/data/desi/{v}/{n}/{k}.npy") for k in cs]
have = lambda v, n: os.path.isdir(f"{R}/data/desi/{v}/{n}") and os.path.exists(f"{R}/data/desi/{v}/{n}/TARGETID.npy")
REG = dict(R3=(195, 229, -3, 5), R7=(130, 142, -3, 5), R25=(127, 225, -7, 3))
inr = lambda ra, de, r: (ra >= r[0]) & (ra < r[1]) & (de >= r[2]) & (de < r[3])
P_LRG = dict(R3=61218, R7=19723, R25=206392)
P_VL = dict(VL2=(450, -19, 361017, 17489, 4103, 58582), VL3=(680, -20, 647289, 31454, 7222, 100209),
            VL4=(1010, -21, 927335, 40724, 13457, 133960), VL5=(1460, -22, 845586, 38364, 13785, 125315))
P_CH = dict(BGS=("BGS_BRIGHT-21.5", .1, .4, 217614, 82429), LRG1=("LRG", .4, .6, 346761, 160510),
            LRG2=("LRG", .6, .8, 533955, 237939), LRG3=("LRG", .8, 1.1, 595419, 264403))
res = dict(howlett={}, slb_lrg={}, slb_bgs={})
for v in ("v1.5", "v1.2"):
    for t, (n, a, b, N, S) in P_CH.items():
        for cap, want in (("NGC", N), ("SGC", S)):
            if have(v, f"{n}_{cap}_dat"):
                z, = load(v, f"{n}_{cap}_dat", "Z"); res["howlett"][f"{v} {t} {cap}"] = dict(found=int(((z > a) & (z < b)).sum()), paper=want)
    if have(v, "LRG_NGC_dat"):
        ra, de, z = load(v, "LRG_NGC_dat", "RA", "DEC", "Z")
        for r, lim in REG.items():
            m = inr(ra, de, lim)
            res["slb_lrg"][f"{v} {r}"] = dict(paper=P_LRG[r], **{f"z{a}-{b}": int((m & (z > a) & (z < b)).sum()) for a, b in ((.4, .8), (.4, 1.), (.4, 1.1))})
    if all(have(v, f"BGS_BRIGHT_{cap}_dat") for cap in ("NGC", "SGC")):
        q = [np.concatenate(p) for p in zip(*[load(v, f"BGS_BRIGHT_{cap}_dat", "RA", "DEC", "Z", "flux_r_dered", "flux_g_dered") for cap in ("NGC", "SGC")])]
        ra, de, z, fr, fg = q
        with np.errstate(all="ignore"):
            mr = 22.5 - 2.5*np.log10(fr); gr = 2.5*np.log10(fr/fg)
        dc = np.interp(z, zg, dcg); mu = 5*np.log10((1+z)*dc*1e5)
        K = dict(noK=0*z, Kpaper=2.5*z - 1.5*gr*z)
        MS = {f"{k} M(h={h})": mr - mu - kk - (0 if h == .7 else 5*np.log10(.7)) for k, kk in K.items() for h in (.7, 1)}
        res.setdefault("bgs_z_min", {})[v] = float(z.min())
        for s, (D, M, *want) in P_VL.items():
            for dn, d in {"dC[Mpc]": dc, "dC[Mpc/h]": .7*dc, "dL[Mpc]": (1+z)*dc, "dL[Mpc/h]": .7*(1+z)*dc}.items():
                for mn, Ms in MS.items():
                    m = (d < D) & (Ms < M)
                    got = [int(m.sum())] + [int((m & inr(ra, de, REG[r])).sum()) for r in ("R3", "R7", "R25")]
                    res["slb_bgs"][f"{v} {s} {dn} {mn}"] = dict(found=got, paper=want, rms_log=float(np.sqrt(np.mean(np.log(np.array(got)/np.array(want)+1e-9)**2))))
json.dump(res, open(out, "w"), indent=1)
for k in ("howlett", "slb_lrg"):
    for a, b in res[k].items(): print(k, a, b)
for s in P_VL:
    best = sorted(((b["rms_log"], a, b["found"], b["paper"]) for a, b in res["slb_bgs"].items() if f" {s} " in a))[:4]
    for q in best: print("%.4f" % q[0], *q[1:])
