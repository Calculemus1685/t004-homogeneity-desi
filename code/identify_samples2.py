"""Follow-up to identify_samples.py. (1) Is the LRG half of arXiv:2511.21585 a recognisable half? (2) For the BGS
samples: for each distance and K-correction convention, solve the magnitude limit that gives the printed total N and
compare the three regional counts, which are then not adjustable. Usage: identify_samples2.py PROJECT_DIR OUT.json"""
import json, sys
import numpy as np
from astropy.cosmology import FlatLambdaCDM
R, out = sys.argv[1:3]; res = {}
load = lambda v, n, *cs: [np.load(f"{R}/data/desi/{v}/{n}/{k}.npy") for k in cs]
REG = dict(R3=(195, 229, -3, 5), R7=(130, 142, -3, 5), R25=(127, 225, -7, 3))
inr = lambda ra, de, r: (ra >= r[0]) & (ra < r[1]) & (de >= r[2]) & (de < r[3])
ra, de, z, tid, w = load("v1.5", "LRG_NGC_dat", "RA", "DEC", "Z", "TARGETID", "WEIGHT")
i = np.arange(len(z)); H = {"even rows": i % 2 == 0, "odd rows": i % 2 == 1, "even TARGETID": tid % 2 == 0, "odd TARGETID": tid % 2 == 1}
for h, m in H.items(): res["LRG " + h] = [int((m & inr(ra, de, l)).sum()) for l in REG.values()]
half = {r: (int(inr(ra, de, l).sum())/2, p) for (r, l), p in zip(REG.items(), (61218, 19723, 206392))}
res["LRG half vs paper, sigma of a random half"] = {r: [h, p, round((p-h)/np.sqrt(h/2), 2)] for r, (h, p) in half.items()}
for k, v in res.items(): print(k, v)
c = FlatLambdaCDM(H0=70, Om0=.3); zg = np.linspace(0, .7, 7001)
ra, de, z, fr, fg = [np.concatenate(p) for p in zip(*[load("v1.5", f"BGS_BRIGHT_{g}_dat", "RA", "DEC", "Z", "flux_r_dered", "flux_g_dered") for g in ("NGC", "SGC")])]
dc = np.interp(z, zg, c.comoving_distance(zg).value); dl = (1+z)*dc
gr = 2.5*np.log10(fr/fg); mr = 22.5-2.5*np.log10(fr); M0 = mr - 5*np.log10(dl*1e5)
reg = [inr(ra, de, l) for l in REG.values()]
P = dict(VL2=(450, -19, 361017, 17489, 4103, 58582), VL3=(680, -20, 647289, 31454, 7222, 100209),
         VL4=(1010, -21, 927335, 40724, 13457, 133960), VL5=(1460, -22, 845586, 38364, 13785, 125315))
Ks = {"0": 0*z, "2.5z-1.5(g-r)z": 2.5*z-1.5*gr*z, "z": z, "2.5log(1+z)": 2.5*np.log10(1+z), "-2.5log(1+z)": -2.5*np.log10(1+z)}
rows = []
for s, (D, Mlim, N, *want) in P.items():
    for dn, d in {"dC Mpc": dc, "dC Mpc/h": .7*dc, "dL Mpc": dl, "dL Mpc/h": .7*dl}.items():
        ins = np.where(d < D)[0]
        for kn, K in Ks.items():
            M = (M0-K)[ins]
            if len(M) < N: continue
            cut = np.partition(M, N-1)[N-1]; sel = ins[M <= cut]
            got = [int(r[sel].sum()) for r in reg]
            chi = float(np.sqrt(np.mean([((g-w)/np.sqrt(w))**2 for g, w in zip(got, want)])))
            rows.append((s, dn, kn, round(float(cut), 3), round(float(cut-Mlim), 3), got, want, round(chi, 2)))
        # no magnitude cut at all, i.e. only a distance cut
        rows.append((s, dn, "none: distance cut only", None, None, [int(len(ins))]+[int(r[ins].sum()) for r in reg], [N]+want, None))
res["BGS"] = rows
json.dump(res, open(out, "w"), indent=0)
for s in P:
    for r in sorted((r for r in rows if r[0] == s and r[-1] is not None), key=lambda r: r[-1])[:6]: print(*r)
