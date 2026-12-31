"""Checks of phase 4's code. Usage: test_exchange.py PROJECT_DIR. Prints each comparison; exits 1 if one fails.
1 four-weight counter = counter tested in phase 2.  2 the variants S and H = lib.full_spheres and lib.random_corrected.  3 Poisson points in a wedge, uniform in
comoving volume: comoving variants give slope 0; d_L with volume gives the thinning, d_L with comoving-uniform randoms does not."""
import sys; P = sys.argv[1]; sys.path.insert(0, f"{P}/code")
import numpy as np, lib, exchange as X
bad = 0
def chk(n, a, b, tol):
    global bad; d = float(np.nanmax(np.abs(np.asarray(a)/np.asarray(b)-1))) if np.ndim(a) else abs(a-b); ok = d <= tol; bad += not ok; print("%-62s %.2g (limit %g) %s" % (n, d, tol, "ok" if ok else "FAILED"))
rng = np.random.default_rng(5); x = rng.random((60000, 3))*300; W = rng.random((60000, 4))+.5; r = np.arange(10, 61, 5.); 
lim = rng.random(3000)*60+10; ok = lim[:, None] >= r; A = X.count4(x[:3000], x, r, list(W.T), lim); B = lib.count(x[:3000], x, r, W[:, 0], rlim=lim); chk("counter, limited spheres", (A[0]*ok).sum(0), (B*ok).sum(0), 1e-5)
u = np.r_[10, 15, 25, 30, 47, 60.]; chk("counter, uneven radii", X.count4(x[:3000], x, u, [W[:, 0]])[0], lib.count(x[:3000], x, u, W[:, 0]), 1e-6)
lim = None; A = X.count4(x[:3000], x, r, list(W.T)); [chk(f"counter, weight {i}", A[i].mean(0), lib.count(x[:3000], x, r, W[:, i]).mean(0), 1e-5) for i in range(4)]
def cat(n, nr, seed, F=True):
    q = np.random.default_rng(seed)
    def pts(m, sp): s = np.sin(np.radians([-7, 3])); a = np.radians(127+98*q.random(m)); e = np.arcsin(s[0]+q.random(m)*np.diff(s)); return np.c_[np.cos(e)*np.cos(a), np.cos(e)*np.sin(a), np.sin(e)], X.uniform_z(m, .4, .8, sp, q)
    u, z = pts(n, "com"); f = lambda z: 1/(1+2*z); ran = {}
    for k, sp in (("nz", "com"), ("uCOM", "com"), ("uDL", "dl")): v, y = pts(nr, sp); ran[k] = v, y, np.ones(nr), np.ones(nr), f(y)
    return X.Catalogue(u, z, 1+.2*q.random(n), f(z), ran, X.ra_patches(lib.radec(u)[0]), .4, .8, lib.R25, dict(dl=np.arange(40, 311, 10.), com=np.arange(16, 153, 4.)))
c = cat(40000, 200000, 1); D = lib.z2d(c.z, "dl"); e = lib.edge_distance(*lib.radec(c.u), D, lib.R25, *lib.z2d(np.array([.4, .8]), "dl"))
chk("variant S = lib.full_spheres", c.run(X.S0)["y"], lib.full_spheres(c.x("dl"), e, c.radii["dl"])[0], 1e-5)
R = c.ran["nz"]; N = lib.random_corrected(c.x("com"), c.W*c.F, R[0]*lib.z2d(R[1], "com")[:, None], R[2]*R[4], c.radii["com"], None, rng); fac = (R[2]*R[4]).sum()/(c.W*c.F).sum()
chk("variant H = lib.random_corrected", c.run(X.H0)["y"]*fac, N[0], 1e-5); chk("variant H, centre out", c.run(X.swap(X.H0, cen="out"))["y"]*fac, N[1], 1e-5)
q = c.run(X.S0); chk("patch sums add up", (q["N"].sum(0)/q["D"].sum(0)), q["y"], 1e-12)
c = cat(240000, 1200000, 2); c.n_any = 20000; iv = X.intervals("LRG_NGC", dict(J1=.374, J2=.372, J3=.362))
g = lambda v: X.gammas(c.run(v), iv[v.split("/")[0]])
for v, want in (("com/full/V", 0), ("com/full/uCOM", 0), ("com/any/nz", 0), ("dl/full/uCOM", 0)):
    y = g(v+"/1/out/plain"); [chk(f"{v} {i}: slope 0", y[i][0], want, .03) for i in list(y)[1:3]]
y = g(X.S0); [chk(f"S {i}: exact quadrature of phase 2", y[i][0], t, .03) for i, t in (("J1", .024), ("J2", .091), ("J3", .288))]
sys.exit(bad > 0)
