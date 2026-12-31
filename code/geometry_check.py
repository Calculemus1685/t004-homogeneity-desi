"""Which distance does arXiv:2511.21585 use for the galaxy POSITIONS? Geometry and published numbers only.

Usage: geometry_check.py results/slb_digitised.json OUT.json
A sphere in the declination wedge of region R25 (dec -7..+3, half-width 5 deg), tangent to both cones and to the outer
radius Dmax, has radius Dmax*s/(1+s), s = sin 5 deg. Sample limits (identify_samples3.py): BGS d_L < 450, 680, 1010,
1460 Mpc; LRG z < 0.8. Fig. 9a gives the radius where the number of usable centres reaches ~zero.
"""
import json, sys
import numpy as np
from astropy.cosmology import FlatLambdaCDM
from scipy.optimize import brentq
dig = json.load(open(sys.argv[1])); s = np.sin(np.radians(5.)); f = s/(1+s)
c = FlatLambdaCDM(H0=70, Om0=.3); h = .7
dc = lambda z: c.comoving_distance(z).value
dl = lambda z: (1+z)*dc(z)
zmax = {k: brentq(lambda z: dl(z)-D, 1e-3, 2) for k, D in dict(VL2=450, VL3=680, VL4=1010, VL5=1460).items()}; zmax["LRG"] = .8
px = 153.5                                   # pixels per decade, Fig. 9a
out = dict(f=f, cutoff={}, slopes={}, gradient={}, centres={})
for k, z in zmax.items():
    x = dig["fig9a"]["curves"][k]["x"][-1]
    r = dict(zmax=z, fig9a_cut=[x*10**(-5/px), x*10**(-3/px)], dL_Mpc=f*dl(z), dL_Mpc_h=f*dl(z)*h, dC_Mpc=f*dc(z), dC_Mpc_h=f*dc(z)*h)
    out["cutoff"][k] = r; print(k, {a: (round(b, 3) if not isinstance(b, list) else [round(q, 1) for q in b]) for a, b in r.items()})
# mean logarithmic slope of the published LRG curve (Fig. 4c)
L = dig["fig4c"]["curves"]["LRG"]; lx, ly = np.log(L["x"]), np.log(L["y"])
for a, b in ((1, 10), (10, 50), (50, 100), (100, 200), (200, 390), (100, 300), (100, 390)):
    out["slopes"][f"{a}-{b}"] = float((np.interp(np.log(b), lx, ly)-np.interp(np.log(a), lx, ly))/np.log(b/a))
print("LRG slopes of the published curve", {k: round(v, 2) for k, v in out["slopes"].items()})
# density in d_L space of a population that is uniform in comoving volume: n ~ d_C^2 dd_C / (d_L^2 dd_L)
dens = lambda z: 1/((1+z)**2*((1+z)+dc(z)*c.H(z).value/299792.458))
for a, b in ((.4, .8), (.4, .6), (.6, .8), (0.01, zmax["VL5"])):
    out["gradient"][f"n({b:.3f})/n({a})"] = float(dens(b)/dens(a))
print("comoving-uniform population placed at d_L:", out["gradient"])
for r in (50, 100, 200, 300, 380):           # nearest and farthest distance at which a full sphere of radius r fits (LRG, d_L units)
    lo, hi = max(r/s, dl(.4)+r), dl(.8)-r
    out["centres"][r] = dict(d_lo=lo, d_hi=hi, z_lo=brentq(lambda z: dl(z)-lo, .1, 2), z_hi=brentq(lambda z: dl(z)-hi, .1, 2),
                             comoving_transverse_Mpc_h=[r/(1+z)*h for z in (brentq(lambda z: dl(z)-hi, .1, 2), brentq(lambda z: dl(z)-lo, .1, 2))])
    print("r =", r, {k: np.round(v, 3).tolist() for k, v in out["centres"][r].items()})
json.dump(out, open(sys.argv[2], "w"), indent=1)
