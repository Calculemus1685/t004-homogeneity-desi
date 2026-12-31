"""Tests against cases with a known answer. Usage: test_estimators.py PROJECT_DIR PART   (PART: counter box profile wedge xi lognormal
fractal_free fractal_centre fractal_far observer)
Each part writes results/tests/PART.json with measured value, exact value, tolerance, pass."""
import json, os, sys, time
sys.path.insert(0, os.path.join(sys.argv[1], "code"))
import numpy as np, lib
from lib import slope, full_spheres, random_corrected, count
P, part = sys.argv[1:3]; t0 = time.time(); res = []; K = dict(K1=(20, 50), K2=(50, 80), K3=(80, 110), K4=(110, 150)); J = dict(J1=(50, 100), J2=(100, 200), J3=(200, 300))
def chk(name, got, exact, tol, **k): res.append(dict(test=name, got=float(got), exact=float(exact), tol=tol, ok=bool(abs(got-exact) <= tol), **k)); print(res[-1])
r = np.arange(20, 201, 4.); rng = np.random.default_rng(7)
def box_edge(x, L): return np.minimum(x, L-x).min(1)
if part == "counter":
    from scipy.spatial import cKDTree
    x = rng.random((60000, 3))*500; T = cKDTree(x); a = count(x[:2000], x, r); b = np.array([T.query_ball_point(x[:2000], q, return_length=True) for q in r]).T
    chk("counts differing from a k-d tree, fraction", (a != b).mean(), 0, 1e-3, largest_difference=float(abs(a-b).max()))
if part == "box":                                    # Poisson points in a cube: gamma = 0 for every estimator
    L = 1000.; f, h, h0 = [], [], []
    for i in range(12):
        x = rng.random((200000, 3))*L; ran = rng.random((2000000, 3))*L
        f.append(full_spheres(x, box_edge(x, L), r, cap=20000, rng=rng)[0]); q = random_corrected(x, np.ones(len(x)), ran, np.ones(len(ran)), r, 10000, rng); h.append(q[0]); h0.append(q[1])
    nb = 2e-4; v = 4/3*np.pi*r**3
    for k, (a, b) in K.items():
        chk(f"full spheres/volume gamma {k}", np.mean([slope(r, n, a, b) for n in f]), 0, .01)
        chk(f"random-corrected, centre not counted, gamma {k}", np.mean([slope(r, n, a, b) for n in h0]), slope(r, 1+1/(10*nb*v), a, b), .01, note="exact = E[1/random count] with 10x randoms, first order")
        chk(f"random-corrected, centre counted, gamma {k}", np.mean([slope(r, n, a, b) for n in h]), slope(r, (1+1/(nb*v))*(1+1/(10*nb*v)), a, b), .01, note="exact includes the centre: 1/(n V)")
    chk("full spheres/volume, density at 100 over truth", np.mean([n[20] for n in f])/nb, 1, .01)
if part == "profile":                                # density ~ r^-0.8 around one centre: gamma = 0.8 exactly
    x = rng.standard_normal((20000000, 3)); x /= np.sqrt((x**2).sum(1))[:, None]; x *= 250*rng.random(len(x))[:, None]**(1/2.2)
    n = count(np.zeros((1, 3)), x, r)[0]/(4/3*np.pi*r**3)
    for k, (a, b) in K.items(): chk(f"r^-0.8 profile gamma {k}", slope(r, n, a, b), .8, .01)
if part == "wedge":                                  # points uniform in comoving volume in the R25 wedge, counted in d_L by procedure S; exact by quadrature
    d0, d1 = lib.z2d(.4, "com"), lib.z2d(.8, "com"); m = 1500000; rr = np.array([20, 30, 40, 50, 60, 75, 100, 125, 150, 175, 200, 225, 250, 275, 300, 325, 350.])
    d = (d0**3+rng.random(m)*(d1**3-d0**3))**(1/3); z = lib.d2z(d, "com"); ra = 127+98*rng.random(m); s = np.sin(np.radians([-7., 3.])); de = np.degrees(np.arcsin(s[0]+rng.random(m)*(s[1]-s[0])))
    D = lib.z2d(z, "dl"); u = np.c_[np.cos(np.radians(de))*np.cos(np.radians(ra)), np.cos(np.radians(de))*np.sin(np.radians(ra)), np.sin(np.radians(de))]
    D0, D1 = lib.z2d(.4, "dl"), lib.z2d(.8, "dl"); e = lib.edge_distance(ra, de, D, lib.R25, D0, D1)
    q = rng.random((400000, 3))*2-1                  # brute-force check of edge_distance: no point of the inscribed ball leaves the wedge
    q = q[(q**2).sum(1) < 1][:200000]; j = rng.integers(0, m, len(q)); y = u[j]*D[j][:, None]+q*e[j][:, None]*.9999; Y = np.sqrt((y**2).sum(1)); a_, b_ = lib.radec(y/Y[:, None])
    chk("inscribed balls leaving the wedge", ((a_ < 127) | (a_ > 225) | (b_ < -7) | (b_ > 3) | (Y < D0) | (Y > D1)).sum(), 0, 0)
    n, nc = full_spheres(u*D[:, None], e, rr, cap=60000, rng=rng)
    zt = np.linspace(.35, .85, 4001); Dt = lib.z2d(zt, "dl"); dt = lib.z2d(zt, "com"); rho = np.gradient(dt**3, Dt**3)*m/((d1**3-d0**3)/3*np.radians(98)*(s[1]-s[0]))
    ex = []
    for R in rr:                                     # mean density in a ball at distance D: shells of radius x cut by the ball
        c = D[e >= R]; c = c if len(c) < 20000 else rng.choice(c, 20000, replace=False); t = np.linspace(-1, 1, 401); x = c[:, None]+R*t; w = np.pi*x*(R*R-(x-c[:, None])**2)/c[:, None]
        ex.append(np.mean(np.trapezoid(w*np.interp(x, Dt, rho), x, axis=1)/(4/3*np.pi*R**3)))
    ex = np.array(ex)
    for R, a, b, c in zip(rr, n, ex, nc): chk(f"n(r) over exact, r = {R:g} Mpc (d_L)", a/b, 1, .02, centres=int(c), n=float(a))
    for k, (a, b) in J.items(): chk(f"gamma {k}, comoving-uniform points in d_L", slope(rr, n, a, b), slope(rr, ex, a, b), .02)
    # density of comoving-uniform points in d_L space from H(z): (d_C/d_L)^2 (dd_C/dz)/(dd_L/dz); own = Om 0.3 for both distances (phase 1), mix = our mocks
    c_ = 299792.458; dC = lambda C, z: C.comoving_distance(z).value; dd = lambda C, z: c_/C.H(z).value
    th = lambda C, z: dC(C, z)**2*dd(C, z)/(((1+z)*dC(lib.C_S, z))**2*((1+z)*dd(lib.C_S, z)+dC(lib.C_S, z)))
    g = lambda z: np.interp(z, zt, rho)
    for z_, ph in ((.6, .6107573895573248), (.8, .39641422637530294)):
        chk(f"thinning z 0.4 to {z_}, Om 0.3 for both distances, against phase 1", th(lib.C_S, z_)/th(lib.C_S, .4), ph, .0005)
        chk(f"thinning z 0.4 to {z_}, comoving Om 0.3152 as in the mocks", g(z_)/g(.4), th(lib.C_H, z_)/th(lib.C_H, .4), .0005)
if part == "xi":                                     # numbers printed or implied by the source of the transfer function
    ob, om, th = lib.OB, lib.OB+lib.OC, 2.728/2.7; k = np.exp(np.linspace(np.log(1e-4), np.log(10), 200000))
    chk("T(k -> 0)", lib.eh98(np.array([1e-5]))[0], 1, 1e-3)
    s = 44.5*np.log(9.83/om)/np.sqrt(1+10*ob**.75); X = lib.Xi(2.5); rr = np.linspace(70, 130, 1201); pk = rr[np.argmax(X(rr)*rr**2)]
    chk("acoustic peak of r^2 xi (Mpc/h) near the source's sound-horizon fit", pk, s*lib.HH, 5)
    x = 8*k; W = 3*(np.sin(x)-x*np.cos(x))/x**3; print("sound horizon fit, Mpc/h", s*lib.HH, "xibar(100)", X.bar(100.), "xi(20)", X(20.))
    q = np.linspace(.01, 100, 200001); chk("xibar(100) by direct integration", 3*np.trapezoid(X(q)*q*q, q)/1e6, X.bar(100.), 1e-5)
if part == "lognormal":                              # periodic cube: N(r) = 1 + A xibar(r)
    A = 2.; cell = 5.; n = 200; L = n*cell; X = lib.Xi(cell/2); F = lib.Lognormal((n,)*3, cell, X, A); print("clipped power", F.neg, "var", F.var); out = []
    from scipy.fft import rfftn, irfftn
    k = 2*np.pi*np.fft.fftfreq(n, cell); kz = 2*np.pi*np.fft.rfftfreq(n, cell); kk = np.sqrt(k[:, None, None]**2+k[None, :, None]**2+kz**2); rb = np.arange(20, 161, 10.)
    for i in range(24):
        d = F.draw(i); x = rng.poisson(d*cell**3*4e-4); m = np.flatnonzero(x); w = np.repeat(m, x.ravel()[m]); pts = (np.c_[np.unravel_index(w, (n,)*3)]+rng.random((len(w), 3)))*cell
        c = pts[box_edge(pts, L) > rb[-1]]; c = c[rng.permutation(len(c))[:15000]]; out.append((count(c, pts, rb)-1).mean(0)/(4/3*np.pi*rb**3)/(4e-4))
    o = np.array(out); m, se = o.mean(0), o.std(0, ddof=1)/np.sqrt(len(o)); ex = 1+A*X.bar(rb)
    for R, a, b, c in zip(rb, m, ex, se): print(R, a, b, c)
    for k_, (a, b) in K.items():
        q = [slope(rb, v, a, b) for v in o]; chk(f"lognormal gamma {k_}", np.mean(q), slope(rb, ex, a, b), .05, stderr=float(np.std(q)/np.sqrt(len(q))))
if part.startswith("fractal"):                       # cube inside a cut-out fractal of outer scale 10^4: pooled conditional density
    n, cell, rmax = 200, 5., 1e4; L = n*cell; rb = np.arange(20, 161, 10.); obs = part != "fractal_free"; org = np.array([1000. if part == "fractal_far" else -L/2, -L/2, -L/2])
    num, den, one = 0, 0, []
    for i in range(120 if obs else 200):
        M = lib.fractal((n,)*3, org, cell, cell, rmax, [i, len(part)], observer=obs); m = np.flatnonzero(M)
        if len(m) < 50: continue
        w = rng.choice(m, min(60000, 20*len(m))); pts = (np.c_[np.unravel_index(w, (n,)*3)]+rng.random((len(w), 3)))*cell; e = box_edge(pts, L) > rb[-1]; c = pts[e]
        if len(c) < 20: continue
        c = c[rng.permutation(len(c))[:3000]]; q = (count(c, pts, rb)-1).mean(0)*len(m)/len(w); f = e.mean()*len(m); num = num+q*f; den += f; one.append([slope(rb, q/rb**3, a, b) for a, b in K.values()])
    ens = num/den/rb**3; one = np.array(one); two = lib.frac_bar(rb, cell, rmax); ex = {k: slope(rb, two, a, b) for k, (a, b) in K.items()}; note = "two-point"
    if obs:                                          # P(x, y | observer) = P1^2 g(x) g(y) g(x-y) exp(-c I3), I3 = int d^3q (m^-3 - rmax^-3)/3, m = largest distance of q to the three points
        N3 = 1500; note = "three-point, observer in the set"; x = org+160+rng.random((400, 3))*(L-320); y = rng.standard_normal((400, 60, 3)); y *= (rng.random((400, 60))**(1/3)/np.sqrt((y**2).sum(2)))[..., None]
        rs = np.array([20, 50, 80, 110, 150.]); g = lambda t: lib.frac_g(t, cell, rmax); nm = lambda v: np.sqrt((v**2).sum(-1)); A = []; lr = np.log(2e4/.5)
        t = np.exp(np.log(.5)+lr*rng.random(N3)); q = rng.standard_normal((N3, 3)); q *= (t/nm(q))[:, None]
        for R in rs:
            Y = x[:, None]+R*y; cen = (x[:, None]+Y)/3; I = np.empty(Y.shape[:2])
            for i in range(len(x)):
                p = cen[i][:, None]+q; mm = np.maximum.reduce([nm(p), nm(p-x[i]), nm(p-Y[i][:, None]), np.full(p.shape[:2], cell)]); I[i] = np.mean(np.where(mm < rmax, (mm**-3-rmax**-3)/3, 0)*4*np.pi*t**3*lr, axis=1)
            A.append(np.mean(g(nm(x))[:, None]*g(nm(Y))*g(R*nm(y))*np.exp(-3*.8/(4*np.pi)*I)))
        A = np.array(A); ex = {k: float(-np.log(A[j+1]/A[j])/np.log(b/a)) for j, (k, (a, b)) in enumerate(K.items())}
    for j, (k_, (a, b)) in enumerate(K.items()): chk(f"{part} gamma {k_}, pooled", slope(rb, ens, a, b), ex[k_], .05, median=float(np.nanmedian(one[:, j])), cubes=len(one), scatter=float(np.nanstd(one[:, j])), exact_is=note, unconditioned=slope(rb, two, a, b))
if part == "observer":                                # density around the observer in the conditioned fractal: exactly the two-point function
    n, cell, rmax = 100, 5., 1e4; rc = np.array([20, 50, 80, 110, 150, 200, 245.]); a_ = (np.arange(n)-n/2+.5)*cell; D0 = np.sqrt(a_[:, None, None]**2+a_[None, :, None]**2+a_**2).ravel()
    sh = np.searchsorted(rc, D0); nv = np.cumsum(np.bincount(sh, minlength=len(rc)+1))[:-1]; o = []
    for i in range(3000): m = np.flatnonzero(lib.fractal((n,)*3, (-n*cell/2,)*3, cell, cell, rmax, [i, 77])); o.append(np.cumsum(np.bincount(sh[m], minlength=len(rc)+1))[:-1]/nv)
    o = np.array(o); e2 = lib.frac_bar(rc, cell, rmax); G = np.array([o[j::50].mean(0) for j in range(50)])
    for a, b in ((20, 80), (50, 150), (80, 245)):
        jk = [slope(rc, (G.sum(0)-G[j])/49, a, b) for j in range(50)]; chk(f"density around the observer, slope {a}-{b}", slope(rc, o.mean(0), a, b), slope(rc, e2, a, b), .05, stderr=float(np.std(jk)*np.sqrt(49)))
json_out = f"{P}/results/tests/{part}.json"; os.makedirs(os.path.dirname(json_out), exist_ok=True)
json.dump(dict(part=part, seconds=round(time.time()-t0, 1), passed=all(x["ok"] for x in res), checks=res), open(json_out, "w"), indent=1); print(part, "PASS" if all(x["ok"] for x in res) else "FAIL", "%.0f s" % (time.time()-t0))
