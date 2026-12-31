"""Shared parts of T004: distances, sphere counter, selection grids, the three mock classes. Import only; no side effects.

Coordinates. "com": comoving, Mpc/h, flat LambdaCDM Om = 0.3151917 (Howlett et al.). "dl": luminosity distance in Mpc, H0 = 70,
Om = 0.3 (Sylos Labini & Antal, METHOD section 4). A point keeps its redshift and direction when it changes coordinates.
"""
import ctypes, os
from concurrent.futures import ThreadPoolExecutor
import numpy as np, healpy as hp, scipy.fft as sf
from scipy.interpolate import CubicSpline, LSQUnivariateSpline
from astropy.cosmology import FlatLambdaCDM
NTH = int(os.environ.get("T004_THREADS", 10)); NSIDE = 256
C_H = FlatLambdaCDM(H0=100, Om0=0.3151917236644108); C_S = FlatLambdaCDM(H0=70, Om0=.3)
_z = np.linspace(0, 1.4, 14001)
_com = C_H.comoving_distance(_z).value; _dl = C_S.luminosity_distance(_z).value
DIST = dict(com=_com, dl=_dl)
def z2d(z, sp): return np.interp(z, _z, DIST[sp])
def d2z(d, sp): return np.interp(d, DIST[sp], _z)

# ------------------------------------------------------------------------------------------------------------- C counter
_lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "build", "libspheres.so"))
_p = lambda a: a.ctypes.data_as(ctypes.c_void_p) if a is not None else None
def count(cen, pts, r, w=None, rlim=None, cell=None):
    """Cumulative (weighted) number of pts within r of each centre; the centre itself is included if it is among pts."""
    cen = np.ascontiguousarray(cen, float); pts = np.ascontiguousarray(pts, float); r = np.ascontiguousarray(r, float)
    w = None if w is None else np.ascontiguousarray(w, float); rlim = None if rlim is None else np.ascontiguousarray(rlim, float)
    if cell is None: cell = max(r[-1]/12, (np.prod(np.ptp(pts, axis=0)+1)/2e7)**(1/3))
    out = np.empty((len(cen), len(r)))
    e = _lib.count_spheres(ctypes.c_int64(len(cen)), _p(cen), _p(rlim), ctypes.c_int64(len(pts)), _p(pts), _p(w), len(r), _p(r), ctypes.c_double(cell), NTH, _p(out))
    if e: raise ValueError(f"count_spheres {e}: radii too close for the lookup table")
    return out

# ------------------------------------------------------------------------------------ linear P(k), Eisenstein & Hu 1998 full fit
OB, OC, HH, NS = .02237, .1200, .6736, .9649      # Howlett et al. sect. 1; neutrinos are left out of the transfer function
def eh98(k_h):
    """Transfer function, full fitting form with baryons (T_c, T_b and all their coefficients) of astro-ph/9709112, k in h/Mpc."""
    k = k_h*HH; ob, om = OB, OB+OC; th = 2.728/2.7; fb, fc = ob/om, 1-ob/om
    zeq = 2.5e4*om*th**-4; keq = 7.46e-2*om*th**-2
    b1 = .313*om**-.419*(1+.607*om**.674); b2 = .238*om**.223
    zd = 1291*om**.251/(1+.659*om**.828)*(1+b1*ob**b2)
    R = lambda z: 31.5*ob*th**-4/(z/1e3); Rd, Req = R(zd), R(zeq)
    s = 2/(3*keq)*np.sqrt(6/Req)*np.log((np.sqrt(1+Rd)+np.sqrt(Rd+Req))/(1+np.sqrt(Req)))
    ks_ = 1.6*ob**.52*om**.73*(1+(10.4*om)**-.95)
    a1 = (46.9*om)**.670*(1+(32.1*om)**-.532); a2 = (12*om)**.424*(1+(45*om)**-.582); ac = a1**-fb*a2**-(fb**3)
    B1 = .944/(1+(458*om)**-.708); B2 = (.395*om)**-.0266; bc = 1/(1+B1*(fc**B2-1))
    q = k/(13.41*keq)
    def T0(a, b): C = 14.2/a+386/(1+69.9*q**1.08); L = np.log(np.e+1.8*b*q); return L/(L+C*q*q)
    f = 1/(1+(k*s/5.4)**4); Tc = f*T0(1, bc)+(1-f)*T0(ac, bc)
    y = (1+zeq)/(1+zd); G = y*(-6*np.sqrt(1+y)+(2+3*y)*np.log((np.sqrt(1+y)+1)/(np.sqrt(1+y)-1)))
    ab = 2.07*keq*s*(1+Rd)**-.75*G; bb = .5+fb+(3-2*fb)*np.sqrt((17.2*om)**2+1); bn = 8.41*om**.435
    st = s/(1+(bn/(k*s))**3)**(1/3)
    Tb = (T0(1, 1)/(1+(k*s/5.2)**2)+ab/(1+(bb/(k*s))**3)*np.exp(-(k/ks_)**1.4))*np.sinc(k*st/np.pi)
    return fb*Tb+fc*Tc
class Xi:
    """Correlation function A * xi_lin(r), smoothed with a Gaussian of rs. A = 1 means sigma_8 = 1; A is the only free number."""
    def __init__(s, rs):
        k = np.exp(np.linspace(np.log(1e-5), np.log(40/max(rs, 1)), 24000)); P = k**NS*eh98(k)**2; dl = np.log(k[1]/k[0])
        x = 8*k; W = 3*(np.sin(x)-x*np.cos(x))/x**3; P /= np.sum(k**3*P*W**2)*dl/(2*np.pi**2); P *= np.exp(-(k*rs)**2)
        s.r = np.r_[0, np.exp(np.linspace(np.log(.2), np.log(6000), 1500))]
        s.xi = np.array([np.sum(k**3*P*np.sinc(k*r/np.pi)*np.exp(-(k*max(r, 1)*2e-3)**2))*dl/(2*np.pi**2) for r in s.r])
        s.x = CubicSpline(s.r, s.xi)
        s.c = CubicSpline(s.r, s.xi*s.r**2).antiderivative()
    def __call__(s, r): return np.where(r < 5900, s.x(np.minimum(r, 5900)), 0.)
    def bar(s, r): return 3*s.c(r)/np.asarray(r, float)**3            # mean of xi inside r
GAM = .8
def frac_g(r, rmin, rmax, g=GAM):
    """1 + xi of the cut-out fractal: balls with centre density c rho^-4 d rho, c = 3 g/(4 pi), rmin < rho < rmax, removed from space."""
    r = np.asarray(r, float); lo = np.clip(r/2, rmin, rmax); F = lambda x: np.log(x)+.75*r/x-r**3/(48*x**3)
    return np.exp(g*(F(rmax)-F(lo)))
def frac_bar(r, rmin, rmax, g=GAM):
    x = np.r_[0, np.exp(np.linspace(np.log(rmin/50), np.log(np.max(r)*1.001), 6000))]; y = frac_g(x, rmin, rmax, g)*x*x
    cum = np.r_[0, np.cumsum((y[1:]+y[:-1])/2*np.diff(x))]; return 3*np.interp(r, x, cum)/np.asarray(r, float)**3
def slope(r, n, a, b):
    """gamma(I) = mean of -dln n/dln r over a..b, from a cubic interpolation of ln n(ln r)."""
    ok = np.isfinite(n) & (np.asarray(n) > 0)
    if ok.sum() < 4 or r[ok][0] > a*1.0001 or r[ok][-1] < b*.9999: return np.nan
    f = CubicSpline(np.log(r[ok]), np.log(n[ok])); return float(-(f(np.log(b))-f(np.log(a)))/np.log(b/a))

# ----------------------------------------------------------------------------------------------------------- random fields
def _par(fn, n, seed):
    """Fill n values in 3 independent streams; the number is fixed, so a seed gives the same mock for any T004_THREADS."""
    m = 3; ss = np.random.SeedSequence(seed).spawn(m); e = np.linspace(0, n, m+1).astype(int)
    with ThreadPoolExecutor(min(m, NTH)) as ex: list(ex.map(lambda t: fn(np.random.Generator(np.random.SFC64(ss[t])), e[t], e[t+1]), range(m)))
class Lognormal:
    def __init__(s, shape, cell, xi, A):
        s.shape = tuple(shape); d = [np.minimum(np.arange(n), n-np.arange(n))*cell for n in shape]
        d2 = (d[0][:, None, None]**2+d[1][None, :, None]**2+d[2][None, None, :]**2)
        t = np.linspace(0, np.sqrt(d2.max())+1, 40000); f = np.log1p(A*xi(t)); out = np.empty(s.shape, np.float32)
        for i in range(shape[0]): out[i] = np.interp(np.sqrt(d2[i]), t, f)
        del d2; P = sf.rfftn(out, workers=NTH).real; s.neg = float(np.sum(np.minimum(P, 0))/np.sum(np.abs(P)))
        s.amp = np.sqrt(np.maximum(P, 0)).astype(np.float32)
        w = np.full(s.amp.shape[2], 2.); w[0] = 1
        if shape[2] % 2 == 0: w[-1] = 1
        s.var = float(np.sum(s.amp.astype(float)**2*w)/np.prod(s.shape))
    def draw(s, seed):
        """1 + delta on the grid, mean 1 by construction of the ensemble."""
        g = np.empty(int(np.prod(s.shape)), np.float32)
        def f(rng, a, b): rng.standard_normal(out=g[a:b], dtype=np.float32)
        _par(f, len(g), seed); F = sf.rfftn(g.reshape(s.shape), workers=NTH); F *= s.amp
        d = sf.irfftn(F, s.shape, workers=NTH, overwrite_x=True); d -= np.float32(s.var/2); np.exp(d, out=d); return d
def fractal(shape, org, cell, rmin, rmax, seed, observer=True, g=GAM):
    """Mask of voxels not covered by any ball. observer=True: the origin of coordinates (we live in a galaxy) is not covered."""
    rng = np.random.default_rng(seed); L = np.array(shape)*cell; org = np.asarray(org, float); c = 3*g/(4*np.pi)
    e = np.exp(np.linspace(np.log(rmin), np.log(rmax), int(np.log(rmax/rmin)/.1)+2)); C, Rr = [], []
    for a, b in zip(e[:-1], e[1:]):
        m = rng.poisson(c/3*(a**-3-b**-3)*np.prod(L+2*b)); u = rng.random(m); rr = (a**-3-u*(a**-3-b**-3))**(-1/3)
        x = org-b+rng.random((m, 3))*(L+2*b)
        if observer: k = (x**2).sum(1) > rr**2; x, rr = x[k], rr[k]
        C.append(x[::-1]); Rr.append(rr[::-1])
    x = np.concatenate(C[::-1]); rr = np.concatenate(Rr[::-1]); mask = np.ones(shape, np.uint8)
    _lib.paint_voids(ctypes.c_int64(len(rr)), _p(np.ascontiguousarray(x)), _p(np.ascontiguousarray(rr)), _p(np.array(shape, np.int64)), _p(org), ctypes.c_double(cell), NTH, _p(mask))
    return mask

# ------------------------------------------------------------------------------------------------------- selection on a grid
R25 = (127., 225., -7., 3.)
class Survey:
    """Expected number of galaxies per voxel, lam, in the coordinates `sp`; everything (galaxies, known-selection randoms) is drawn from it.

    sample: LRG_NGC | BGS215_NGC | VL5_R25.  radial: 'nz' = smooth fit to the catalogue's n(z); 'flat' = constant density in `sp`.
    Angular: healpix map of the DESI randoms' summed WEIGHT, which carries footprint, vetoes and completeness (A9)."""
    SPEC = dict(LRG_NGC=("LRG_NGC", "LRG_NGC", .4, .8, 880716, "nz"), BGS215_NGC=("BGS_BRIGHT-21.5_NGC", "BGS_BRIGHT_NGC", .1, .4, 217614, "nz"),
                VL5_R25=("BGS_BRIGHT_NGC", "BGS_BRIGHT_NGC", .01, None, 125315, "flat"))
    def __init__(s, P, sample, sp, cell, pad, radial=None):
        f, fr, z0, z1, N, rad = s.SPEC[sample]; s.sample, s.sp, s.cell = sample, sp, cell; radial = radial or rad
        z1 = z1 or float(np.interp(1460., DIST["dl"], _z)); s.z0, s.z1, s.N = z0, z1, N
        L = lambda d, c: np.load(f"{P}/data/desi/v1.5/{d}/{c}.npy")
        ra, de, w = L(fr+"_ran0", "RA"), L(fr+"_ran0", "DEC"), L(f+"_ran0", "WEIGHT").astype(float)
        if sample == "VL5_R25": k = (ra > R25[0]) & (ra < R25[1]) & (de > R25[2]) & (de < R25[3]); ra, de, w = ra[k], de[k], w[k]
        s.map = np.bincount(hp.ang2pix(NSIDE, ra, de, lonlat=True), w, hp.nside2npix(NSIDE)); mn = s.map[s.map > 0].mean()
        ct = np.bincount(hp.ang2pix(NSIDE, ra, de, lonlat=True), minlength=len(s.map)); s.cmap = np.where(ct > 0, s.map/np.maximum(ct, 1), .7)*np.median(ct[ct > 0])/mn; s.map /= mn
        q = np.radians(ra[::20]), np.radians(de[::20]); u = np.c_[np.cos(q[1])*np.cos(q[0]), np.cos(q[1])*np.sin(q[0]), np.sin(q[1])]
        s.V = np.linalg.eigh(np.cov(u.T))[1]; u = u@s.V                      # rotated frame: smallest box
        d0, d1 = z2d(z0, sp), z2d(z1, sp); x = np.r_[u*d0, u*d1]; lo, hi = x.min(0)-3*cell, x.max(0)+3*cell
        s.org = lo-pad/2; s.shape = tuple(sf.next_fast_len(int(np.ceil((hi-lo+pad)[i]/cell)), real=True) for i in range(3))
        if radial == "nz":                                                 # density per unit volume of `sp`
            z = L(f+"_ran0", "Z"); wz = w; e = np.linspace(z0, min(z1+.05, 1.1) if f.startswith("LRG") else z1, 121)
            h = np.histogram(z, e, weights=wz)[0]; m = (e[1:]+e[:-1])/2; n = h/np.diff(z2d(e, sp)**3)
            kn = np.linspace(e[0], e[-1], 10)[1:-1]; s.nz = LSQUnivariateSpline(m, n/n.mean(), kn, k=3)
        else: s.nz = lambda z: np.ones_like(z)
        idx, lam = [], []; c = [s.org[i]+(np.arange(s.shape[i])+.5)*cell for i in range(3)]
        def plane(i):
            Y, Z = np.meshgrid(c[1], c[2], indexing="ij"); d = np.sqrt(c[0][i]**2+Y**2+Z**2); k = np.flatnonzero((d > d0-cell) & (d < d1+cell) & (d > 0))
            d = d.ravel()[k]; v = np.c_[np.full(len(k), c[0][i]), Y.ravel()[k], Z.ravel()[k]]/d[:, None]@s.V.T
            l = s.map[hp.vec2pix(NSIDE, *v.T)]*np.maximum(s.nz(np.clip(d2z(d, sp), z0, z1)), 0); g = l > 0
            return k[g]+i*s.shape[1]*s.shape[2], l[g].astype(np.float32)
        with ThreadPoolExecutor(NTH) as ex: res = list(ex.map(plane, range(s.shape[0])))
        s.idx = np.concatenate([a for a, _ in res]); s.lam = np.concatenate([b for _, b in res]); s.A = s.N/s._inside(); s.lam *= s.A; s.inside = s.N/s.lam.sum(dtype=float)
    def _inside(s):
        """Mean number inside the redshift limits per unit of the present lam, by one large Poisson draw."""
        t = s.lam.sum(dtype=float); q = s.points(s.lam*(2e7/t), 12345); return len(q["z"])/2e7*t
    def points(s, lam, seed):
        """Poisson points, uniform inside their voxel: redshift, unit vector (equatorial), expected density at the voxel."""
        n = np.empty(len(lam), np.int32)
        def f(rng, a, b): n[a:b] = rng.poisson(lam[a:b])
        _par(f, len(n), list(np.atleast_1d(seed))+[1]); k = np.repeat(np.flatnonzero(n), n[n > 0]); i = s.idx[k]; m = len(i); u = np.empty((m, 3))
        def g(rng, a, b): u[a:b] = rng.random((b-a, 3))
        _par(g, m, list(np.atleast_1d(seed))+[2]); yz = s.shape[1]*s.shape[2]
        x = s.org+(np.c_[i//yz, (i % yz)//s.shape[2], i % s.shape[2]]+u)*s.cell; d = np.sqrt((x*x).sum(1)); z = d2z(d, s.sp)
        g_ = (z > s.z0) & (z < s.z1); return dict(z=z[g_], u=(x[g_]/d[g_, None])@s.V.T, lam=s.lam[k[g_]])
def survey(P, sample, sp, cell, pad=200., radial=None):
    """Survey, built once and kept in data/cache (delete the file after any change to Survey)."""
    import pickle
    f = f"{P}/data/cache/{sample}_{sp}_{cell:g}_{pad:g}_{radial or 'default'}"; os.makedirs(os.path.dirname(f), exist_ok=True)
    if not os.path.exists(f+".pkl"):
        s = Survey(P, sample, sp, cell, pad, radial); a = s.idx, s.lam; zz = np.linspace(s.z0, s.z1, 400); s.nzt = np.asarray(s.nz(zz))
        np.save(f+"_idx.npy", a[0].astype(np.int32)); np.save(f+"_lam.npy", a[1]); s.zz = zz; s.idx = s.lam = s.nz = None
        pickle.dump(s.__dict__, open(f+".pkl", "wb"))
    s = Survey.__new__(Survey); s.__dict__.update(pickle.load(open(f+".pkl", "rb"))); s.idx = np.load(f+"_idx.npy"); s.lam = np.load(f+"_lam.npy"); return s
def nbar(s, z, u):
    """Expected density of the selection at redshift z and direction u, per (Mpc/h)^3 comoving; what the catalogue calls NX: completeness is the mean
    random WEIGHT in the pixel (it follows the number of overlapping tiles), not the pixel's covered fraction."""
    j = np.interp(z, s.zz, s.nzt*np.gradient(z2d(s.zz, s.sp)**3, z2d(s.zz, "com")**3)); return s.A/s.cell**3*j*s.cmap[hp.vec2pix(NSIDE, *u.T)]
def radec(u): return np.degrees(np.arctan2(u[:, 1], u[:, 0])) % 360, np.degrees(np.arcsin(np.clip(u[:, 2], -1, 1)))

# ------------------------------------------------------------------------------------------------------------- estimators
def edge_distance(ra, de, d, box, dmin, dmax):
    """Distance from a point to the boundary of an RA-Dec-distance wedge (inside points)."""
    a = np.radians; r0, r1, b0, b1 = box
    def cone(t): t = a(t); return np.where(t < np.pi/2, d*np.sin(np.minimum(t, np.pi/2)), d)
    def plane(t): t = a(t); return np.where(t < np.pi/2, d*np.cos(a(de))*np.sin(np.minimum(t, np.pi/2)), d*np.cos(a(de)))
    return np.minimum.reduce([cone(de-b0), cone(b1-de), plane(ra-r0), plane(r1-ra), d-dmin, dmax-d])
def full_spheres(x, edge, r, ran=None, cap=None, rng=None):
    """Mean over centres whose sphere lies inside. ran None: count/volume, centre excluded (procedure S). Else count/random count.
    ran may be a list of such; the result is then a list, all from the same centres.
    cap: at most that many centres per radius bracket (random)."""
    r = np.asarray(r, float); num = np.zeros(len(r)); nc = np.zeros(len(r), int); I = np.arange(len(x))
    use = I[edge >= r[0]]
    if cap and len(use) > cap:                                             # keep every centre that reaches large r, thin the rest
        o = np.argsort(-edge[use]); big = use[o[:cap//2]]; rest = use[o[cap//2:]]; p = (cap-cap//2)/len(rest)
        rest = rng.choice(rest, cap-cap//2, replace=False); use = np.r_[big, rest]; w = np.r_[np.ones(len(big)), np.full(len(rest), 1/p)]
    else: w = np.ones(len(use))
    ok = edge[use][:, None] >= r; g = count(x[use], x, r, rlim=edge[use])-1; nc = (edge[:, None] >= r).sum(0); out = []
    for R in (ran if isinstance(ran, list) else [ran]):
        o = ok
        if R is None: q = g/(4/3*np.pi*r**3)
        else:
            q = count(x[use], R, r, rlim=edge[use]); o = ok & (q > 0)
            with np.errstate(all="ignore"): q = g/q*(len(R)/len(x))
        W = w[:, None]*o
        with np.errstate(all="ignore"): out.append(np.sum(np.where(o, q, 0)*W, 0)/W.sum(0))
    return (out if isinstance(ran, list) else out[0]), nc
def random_corrected(xg, wg, xr, wr, r, ncen, rng, limit10=True):
    """Procedure H: weighted mean over centres of (sum w_g/sum w_r in the sphere) x (sum w_r/sum w_g). Returns with and without the centre."""
    if limit10 and len(xr) > 10*len(xg): k = rng.choice(len(xr), 10*len(xg), replace=False); xr, wr = xr[k], wr[k]
    c = np.arange(len(xg)) if ncen is None or ncen >= len(xg) else rng.choice(len(xg), ncen, replace=False)
    g = count(xg[c], xg, r, wg); q = count(xg[c], xr, r, wr); f = wr.sum()/wg.sum(); w = wg[c][:, None]*(q > 0); q[q == 0] = 1
    return (w*g/q).sum(0)/w.sum(0)*f, (w*(g-wg[c][:, None])/q).sum(0)/w.sum(0)*f
