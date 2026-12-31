"""Core of phase 4: any mixture of the steps of procedures S and H on one catalogue. Import only.

A variant is a string SPACE/BOUNDARY/NORM/GW/CENTRE/MEAN:
  SPACE     dl (luminosity distance, Mpc) | com (comoving, Mpc/h)
  BOUNDARY  full (sphere inside the region) | any
  NORM      V (sphere volume) | uDL, uCOM (random points uniform in d_L volume / in comoving volume) | nz (redshifts as in the catalogue);
            suffix 0: completeness switched off
  GW        1 | W (WEIGHT) | WF (WEIGHT x FKP): weight of the counted galaxies; the randoms get their completeness weight, times FKP for WF
  CENTRE    out | in: is the central galaxy counted in its own sphere
  MEAN      plain | wt (centres weighted by WEIGHT x FKP)
S = dl/full/V/1/out/plain.   H = com/any/nz/WF/in/wt."""
import ctypes, os
import numpy as np, lib
_l4 = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "build", "libspheres4.so"))
def count4(cen, pts, r, W, rlim=None):
    """lib.count for up to four weights at once; returns a list of arrays."""
    A = lambda a: np.ascontiguousarray(a, float); cen, pts, r = A(cen), A(pts), A(r); w = np.zeros((len(pts), 4)); rlim = None if rlim is None else A(rlim)
    for i, a in enumerate(W): w[:, i] = 1. if a is None else a
    cell = max(r[-1]/12, (np.prod(np.ptp(pts, axis=0)+1)/2e7)**(1/3)); out = np.empty((len(cen), len(r), 4)); p = lib._p
    e = _l4.count_spheres4(ctypes.c_int64(len(cen)), p(cen), p(rlim), ctypes.c_int64(len(pts)), p(pts), p(w), len(r), p(r), ctypes.c_double(cell), lib.NTH, p(out))
    if e: raise ValueError(f"count_spheres4 {e}")
    return [out[:, :, i].copy() for i in range(len(W))]
S0, H0 = "dl/full/V/1/out/plain", "com/any/nz/WF/in/wt"
K = dict(K1=(20, 50), K2=(50, 80), K3=(80, 110), K4=(110, 150)); J = dict(J1=(50, 100), J2=(100, 200), J3=(200, 300))
def swap(v, **k):
    n = ["sp", "b", "norm", "gw", "cen", "mean"]; q = dict(zip(n, v.split("/"))); q.update(k); return "/".join(q[i] for i in n)
def variants():
    """Factorial distance x boundary x normalisation with the minor steps (weights, centre, mean) as in S and as in H, plus single minor swaps."""
    out = []
    for m in ("1/out/plain", "WF/in/wt"):
        for sp in ("dl", "com"):
            for b in ("full", "any"): out += [f"{sp}/{b}/{n}/{m}" for n in (["V", "uDL", "uCOM", "nz"] if sp == "dl" else ["V", "uCOM", "nz"])]
    out += [swap(S0, gw="W"), swap(S0, gw="WF"), swap(S0, cen="in"), swap(S0, mean="wt"), swap(S0, norm="uDL0"), swap(S0, norm="nz0")]
    out += [swap(H0, gw="W"), swap(H0, gw="1"), swap(H0, cen="out"), swap(H0, mean="plain"), swap(H0, norm="nz0")]
    return list(dict.fromkeys(out))
def factor(z):
    """Comoving Mpc/h per Mpc of d_L for a small sphere of equal volume at redshift z."""
    h = np.array([z-.001, z+.001]); return float((np.diff(lib.z2d(h, "com")**3)/np.diff(lib.z2d(h, "dl")**3))[0]**(1/3))
def uniform_z(n, z0, z1, sp, rng): a, b = lib.z2d(np.array([z0, z1]), sp); return lib.d2z((a**3+rng.random(n)*(b**3-a**3))**(1/3), sp)
class Catalogue:
    """u, z: galaxies; W, F: WEIGHT and FKP. ran: dict NORM -> (u, z, w with completeness, w without, F). patch: integer per galaxy. box: region or None."""
    def __init__(s, u, z, W, F, ran, patch, z0, z1, box, radii, n_any=None, n_full=None, rng=None):
        s.u, s.z, s.W, s.F, s.ran, s.patch, s.z0, s.z1, s.box, s.radii = u, z, W, F, ran, patch, z0, z1, box, radii
        s.n_any, s.n_full, s.rng, s.memo, s.np = n_any, n_full, rng or np.random.default_rng(1), {}, int(patch.max())+1
    def x(s, sp):
        if ("x", sp) not in s.memo: s.memo["x", sp] = s.u*lib.z2d(s.z, sp)[:, None]
        return s.memo["x", sp]
    def xr(s, n, sp):
        if ("x", n, sp) not in s.memo: s.memo["x", n, sp] = s.ran[n][0]*lib.z2d(s.ran[n][1], sp)[:, None]
        return s.memo["x", n, sp]
    def centres(s, sp, b):
        if ("c", sp, b) in s.memo: return s.memo["c", sp, b]
        r = s.radii[sp]; n = len(s.z); I = np.arange(n); p = np.ones(n); e = None
        if b == "any":
            if s.n_any and n > s.n_any: I = s.rng.choice(n, s.n_any, replace=False); p = np.ones(len(I))
            ok = np.ones((len(I), len(r)), bool)
        else:
            ra, de = lib.radec(s.u); e = lib.edge_distance(ra, de, lib.z2d(s.z, sp), s.box, *lib.z2d(np.array([s.z0, s.z1]), sp)); I = I[e >= r[0]]; p = np.ones(len(I))
            if s.n_full and len(I) > s.n_full:                          # keep the centres reaching farthest, thin the rest
                o = np.argsort(-e[I]); h = s.n_full//2; big, rest = I[o[:h]], I[o[h:]]; m = s.n_full-h; I = np.r_[big, s.rng.choice(rest, m, replace=False)]; p = np.r_[np.ones(h), np.full(m, len(rest)/m)]
            e = e[I]; ok = e[:, None] >= r
        s.memo["c", sp, b] = I, p, e, ok; return s.memo["c", sp, b]
    def _count(s, sp, pts, W):
        """Both kinds of spheres in one call: {boundary: list of count arrays}."""
        bs = ("full", "any") if s.box else ("any",); C = [s.centres(sp, b) for b in bs]; r = s.radii[sp]; I = np.concatenate([c[0] for c in C]); lim = np.concatenate([c[2] if c[2] is not None else np.full(len(c[0]), 2*r[-1]) for c in C])
        A = count4(s.x(sp)[I], pts, r, W, lim); n = len(C[0][0]); return {b: [a[:n] if k == 0 else a[n:] for a in A] for k, b in enumerate(bs)}
    def gal(s, sp, b, gw):
        if (sp, b, gw) not in s.memo:
            for q, A in s._count(sp, s.x(sp), [None, s.W, s.W*s.F]).items():
                for n, a in zip(("1", "W", "WF"), A): s.memo[sp, q, n] = a
        return s.memo[sp, b, gw]
    def rnd(s, sp, b, norm, fkp):
        if (sp, b, norm, fkp) not in s.memo:
            n = norm.rstrip("0"); u, z, w, w0, F = s.ran[n]
            for q, A in s._count(sp, s.xr(n, sp), [w, w0, w*F, w0*F]).items():
                for (m, k), a in zip(((n, False), (n+"0", False), (n, True), (n+"0", True)), A): s.memo[sp, q, m, k] = a
        return s.memo[sp, b, norm, fkp]
    def run(s, v):
        """Sums over centres per sky patch: numerator, denominator [patch, r]; and the plain standard error over spheres."""
        sp, b, norm, gw, cen, mean = v.split("/"); r = s.radii[sp]; I, p, e, ok = s.centres(sp, b); g = s.gal(sp, b, gw)
        if cen == "out": g = g-(1. if gw == "1" else (s.W if gw == "W" else s.W*s.F)[I][:, None])
        if norm == "V": q = g/(4/3*np.pi*r**3)
        else: d = s.rnd(sp, b, norm, gw == "WF"); ok = ok & (d > 0); q = g/np.where(d > 0, d, 1)
        w = p if mean == "plain" else p*(s.W*s.F)[I]; w = w[:, None]*ok; pa = s.patch[I]; N = np.zeros((s.np, len(r))); D = np.zeros((s.np, len(r))); q = np.where(ok, q, 0)
        np.add.at(N, pa, w*q); np.add.at(D, pa, w); n = ok.sum(0)
        with np.errstate(all="ignore"): m = N.sum(0)/D.sum(0); se = np.sqrt((w*(q-m)**2).sum(0)/w.sum(0)/n)/m
        return dict(r=r, y=m, N=N, D=D, n=n, naive=se)
def gammas(R, iv):
    """Slope in every interval, and its jackknife error from leaving out the centres of one patch at a time."""
    g = {}; N, D = R["N"], R["D"]; use = np.flatnonzero(D.sum(1) > 0)
    for i, (a, b) in iv.items():
        v = lib.slope(R["r"], R["y"], a, b); w = []
        if np.isfinite(v):
            for p in use:
                with np.errstate(all="ignore"): w.append(lib.slope(R["r"], (N.sum(0)-N[p])/(D.sum(0)-D[p]), a, b))
        w = np.array(w); w = w[np.isfinite(w)]; g[i] = (v, float(np.sqrt((len(w)-1)/len(w)*np.sum((w-w.mean())**2))) if len(w) > 2 else np.nan)
    return g
def ra_patches(ra, n=20): return np.clip(((ra-lib.R25[0])/(lib.R25[1]-lib.R25[0])*n).astype(int), 0, n-1)
RAD = dict(LRG_NGC=dict(dl=np.arange(40, 311, 10.), com=np.arange(16, 153, 4.)), BGS215_NGC=dict(dl=np.arange(40, 211, 5.), com=np.arange(16, 153, 4.)), VL5_R25=dict(dl=np.arange(40, 211, 5.), com=np.arange(16, 153, 4.)))
RAD["VL5_R25"]["dl"] = np.r_[np.arange(30, 116, 5.), np.arange(120, 211, 10.)]
RADM = dict(LRG_NGC=dict(dl=np.arange(40, 311, 10.), com=np.arange(16, 113, 4.)), BGS215_NGC=dict(dl=np.arange(40, 106, 5.), com=np.arange(16, 89, 4.)), VL5_R25=dict(dl=np.arange(30, 106, 5.), com=np.arange(16, 65, 4.)))   # mocks: no farther than S reaches
def intervals(sample, com_factor):
    """Intervals per space; C1-C3 are the comoving counterparts of J1-J3 (A20)."""
    return dict(dl=J, com=dict(**{"C"+i[1]: (a*com_factor[i], b*com_factor[i]) for i, (a, b) in J.items()}, **K))
