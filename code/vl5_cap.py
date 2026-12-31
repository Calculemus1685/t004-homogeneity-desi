"""Is the low VL5 slope a property of the galaxies or of the strip R25? Full-correction slope (any sphere, comoving, n(z) randoms, no weights, centre out) of VL5
in the whole northern cap and in strips of R25's size elsewhere in it. Usage: vl5_cap.py PROJECT_DIR OUT.json"""
import json, os, sys; P, out = os.path.abspath(sys.argv[1]), sys.argv[2]; sys.path.insert(0, f"{P}/code")
import numpy as np, lib, exchange as X
L = lambda v, s, c: np.load(f"{P}/data/desi/{v}/{s}/{c}.npy").astype(float); g, q = "BGS_BRIGHT_NGC_dat", "BGS_BRIGHT_NGC_ran0"; rng = np.random.default_rng(21); r = np.arange(16, 65, 4.)
ra, de, z, W = [L("v1.2", g, c) for c in ("RA", "DEC", "Z", "WEIGHT")]; k = (z > 0) & (z < float(lib.d2z(1460., "dl"))); k &= 22.5-2.5*np.log10(L("v1.2", g, "flux_r_dered"))-5*np.log10(lib.z2d(np.maximum(z, 1e-4), "dl")*1e5)-2.5*z < -22; ra, de, z = ra[k], de[k], z[k]
rr, rd, rw = [L("v1.5", q, c) for c in ("RA", "DEC", "WEIGHT")]; j = np.flatnonzero(rw > 0); j = rng.choice(j, 10*len(z), replace=False); rr, rd, rw = rr[j], rd[j], rw[j]; rz = rng.choice(z, len(j))
v = lambda a, e, d: np.c_[np.cos(np.radians(e))*np.cos(np.radians(a)), np.cos(np.radians(e))*np.sin(np.radians(a)), np.sin(np.radians(e))]*d[:, None]
x, y = v(ra, de, lib.z2d(z, "com")), v(rr, rd, lib.z2d(rz, "com")); iv = dict(C1=(26.351, 52.703), K1=(20, 50)); I = rng.choice(len(z), 60000, replace=False)
n = lib.count(x[I], x, r)-1; m = lib.count(x[I], y, r, rw); f = lambda s: {i: lib.slope(r, (n[s]/np.where(m[s] > 0, m[s], 1)).mean(0), *b) for i, b in iv.items()}
N = (n/m).mean(0)*rw.sum()/len(z)                              # scaled count, 1 = mean density
# amplitude for the lognormal mocks, matched at 20-40 Mpc/h only (METHOD section 6); reference = the phase 2 mocks (b) minus (a) of the same sample, made with A0
M = np.load(f"{P}/results/mocks_packed.npz"); rF = M["VL5_R25_b/r_F"]; rF = rF[0] if rF.ndim > 1 else rF; h = (rF <= 40) & (np.arange(len(rF)) < M["VL5_R25_b/FRk"].shape[1]); t = h[:M["VL5_R25_b/FRk"].shape[1]]; A0 = json.load(open(f"{P}/results/amplitude.json"))["VL5_R25"]["A"]
d = np.nanmean(M["VL5_R25_b/FRk"], 0)[t]-np.nanmean(M["VL5_R25_a/FRk"], 0)[t]; e = np.interp(rF[h], r, N)-1; A = float(A0*(d*e).sum()/(d*d).sum()); print("A", A, "A0", A0, "data N-1", e, "mock at A", d*A/A0)
res = dict(cap=dict(N=len(z), centres=len(I), r=r.tolist(), scaled_count=N.tolist(), gamma=f(np.ones(len(I), bool))), amplitude=dict(A=A, A0=A0, r=rF[h].tolist(), data=e.tolist(), mock_at_A=(d*A/A0).tolist()), strips=[]); print("whole cap", res["cap"])
for lo in (-7, 3, 13, 23, 33, 43, 53, 63):                        # strips 10 degrees high; RA width chosen so that the solid angle is R25's
    w = 98*(np.sin(np.radians(3))-np.sin(np.radians(-7)))/(np.sin(np.radians(lo+10))-np.sin(np.radians(lo))); a0 = 176-w/2; b = (de[I] >= lo) & (de[I] < lo+10) & (ra[I] >= a0) & (ra[I] < a0+w)
    if b.sum() > 3000: res["strips"].append(dict(dec=[lo, lo+10], ra=[a0, a0+w], centres=int(b.sum()), gamma=f(b))); print(res["strips"][-1])
json.dump(res, open(out, "w"), indent=1)
