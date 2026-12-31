"""Direct test, nothing solved for: depth = luminosity distance in Mpc (H0=70, Om=0.3), M_r = m_r - mu - 2.5 z.
Compared with all 16 galaxy counts of Tables 2 and 3 of arXiv:2511.21585. Usage: identify_samples3.py PROJECT_DIR OUT.json"""
import json, sys
import numpy as np
from astropy.cosmology import FlatLambdaCDM
R, out = sys.argv[1:3]
REG = dict(R3=(195, 229, -3, 5), R7=(130, 142, -3, 5), R25=(127, 225, -7, 3))
P = dict(VL2=(450, -19, 361017, 17489, 4103, 58582), VL3=(680, -20, 647289, 31454, 7222, 100209),
         VL4=(1010, -21, 927335, 40724, 13457, 133960), VL5=(1460, -22, 845586, 38364, 13785, 125315))
c = FlatLambdaCDM(H0=70, Om0=.3); zg = np.linspace(0, .7, 7001); g = c.comoving_distance(zg).value; res = {}
for v in ("v1.5", "v1.2"):
    ra, de, z, f = [np.concatenate(p) for p in zip(*[[np.load(f"{R}/data/desi/{v}/BGS_BRIGHT_{cap}_dat/{k}.npy") for k in ("RA", "DEC", "Z", "flux_r_dered")] for cap in ("NGC", "SGC")])]
    dc = np.interp(z, zg, g); dl = (1+z)*dc; M = 22.5-2.5*np.log10(f)-5*np.log10(dl*1e5)-2.5*z
    for dn, d in {"dL Mpc": dl, "dC Mpc": dc}.items():
        for s, (D, Ml, *want) in P.items():
            m = (d < D) & (M < Ml)
            got = [int(m.sum())]+[int((m & (ra >= a) & (ra < b) & (de >= p) & (de < q)).sum()) for a, b, p, q in REG.values()]
            res[f"{v} {dn} {s}"] = dict(found=got, paper=want); print(v, dn, s, got, want, [round(100*(a/b-1), 3) for a, b in zip(got, want)], "%")
json.dump(res, open(out, "w"), indent=1)
