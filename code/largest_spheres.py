"""Revision: the largest sphere in the strip, computed separately in luminosity distance and in comoving distance, and what the first one looks like in comoving coordinates.
Usage: largest_spheres.py PROJECT_DIR OUT.json
A sphere touching both cones of declination (half-width 5 deg) and the outer limit D has radius D s/(1+s), s = sin 5 deg, and its centre at D/(1+s). The two spheres have different centres, and neither maps into the other:
radial and transverse lengths shrink by different factors between the two coordinates."""
import json, sys; P, out = sys.argv[1:3]
import numpy as np
from astropy.cosmology import FlatLambdaCDM
from scipy.optimize import brentq
from scipy.integrate import quad
s = np.sin(np.radians(5.)); OM = {"0.3": .3, "0.3152": .3151917236644108}; ZM = .8; dL = FlatLambdaCDM(H0=70, Om0=.3); res = dict(zmax=ZM, luminosity={}, comoving={}, image={}, small_sphere_factor={})
lum = lambda z: dL.luminosity_distance(z).value; zl = lambda d: brentq(lambda z: lum(z)-d, 1e-4, 3)
D = lum(ZM); r = D*s/(1+s); c = D-r; res["luminosity"] = dict(radius_Mpc=r, centre_Mpc=c, centre_z=zl(c), near_z=zl(c-r), far_z=zl(c+r))
for k, om in OM.items():
    C = FlatLambdaCDM(H0=100, Om0=om); com = lambda z: C.comoving_distance(z).value; zc = lambda d: brentq(lambda z: com(z)-d, 1e-4, 3)
    d = com(ZM); q = d*s/(1+s); res["comoving"][k] = dict(radius_Mpc_h=q, centre_Mpc_h=d-q, centre_z=zc(d-q))
    # check by brute force: maximise min(distance to the cones, distance to the outer limit) along the axis
    x = np.linspace(0, d, 200001); b = np.minimum(x*s, d-x).max(); assert abs(b-q) < .01
    m = com(zl(c)); u = np.linspace(0, np.pi, 4001); X, Y = c+r*np.cos(u), r*np.sin(u); R = np.hypot(X, Y); g = np.linspace(c-r-1, c+r+1, 1500); G = np.interp(R, g, [com(zl(t)) for t in g])   # the surface, mapped along the line of sight
    lam = lambda t: 2*np.pi*(1-(t*t+c*c-r*r)/(2*t*c)); rr = np.linspace(c-r, c+r, 20001); cc = np.interp(rr, g, [com(zl(t)) for t in g]); V = np.trapezoid(lam(rr)*cc**2*np.gradient(cc, rr), rr)      # solid angle of each shell inside the sphere
    assert abs(np.trapezoid(lam(rr)*rr**2, rr)/(4/3*np.pi*r**3)-1) < 1e-4
    res["image"][k] = dict(towards_us=m-com(zl(c-r)), away_from_us=com(ZM)-m, across=float((G*Y/R).max()), equal_volume_radius=float((3*V/4/np.pi)**(1/3)))
    J = json.load(open(f"{P}/results/exchange_data/LRG_NGC.json")); h = 1e-3
    res["small_sphere_factor"][k] = {i: float(((com(z+h)**3-com(z-h)**3)/(lum(z+h)**3-lum(z-h)**3))**(1/3)) for i, z in J["zbar"].items()}
json.dump(res, open(out, "w"), indent=1); print(json.dumps(res, indent=1))
