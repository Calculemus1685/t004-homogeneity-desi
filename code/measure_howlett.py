"""Procedure H on the DESI galaxies, as published (METHOD section 3): v1.5, comoving Mpc/h, WEIGHT x WEIGHT_FKP, every galaxy a centre, any sphere, centre
counted, random-corrected, weighted mean. Compared with the released table of the same sample. Radii 20 to 164 (step 4), every 8th of the published ones.
Differences: random file 0 only (published: 0-2, thinned to 10 per galaxy), our counter instead of a KD-tree.
Usage: measure_howlett.py PROJECT_DIR OUT_DIR BIN_CAP [NCEN]     BIN_CAP e.g. LRG2_NGC, BGS_NGC; NCEN: random subset of centres, 0 = all
T004_THIN=f keeps a random fraction f of the randoms (test of the bias from finite random density); output gets the suffix _thin.
T004_SEED (default 1): which randoms are kept when there are more than 10 per galaxy; suffix _seed"""
import json, os, sys, time; P, od, tag = os.path.abspath(sys.argv[1]), sys.argv[2], sys.argv[3]; ncen = int(sys.argv[4]) or None if len(sys.argv) > 4 else None; thin = float(os.environ.get("T004_THIN", 1))
sys.path.insert(0, f"{P}/code")
import numpy as np, lib
b, cap = tag.split("_"); z0, z1 = dict(BGS=(.1, .4), LRG1=(.4, .6), LRG2=(.6, .8), LRG3=(.8, 1.1))[b]; s = ("BGS_BRIGHT-21.5" if b == "BGS" else "LRG")+"_"+cap
L = lambda d, c: np.load(f"{P}/data/desi/v1.5/{d}/{c}.npy").astype(float); g, q = s+"_dat", s+"_ran0"; pos = f"BGS_BRIGHT_{cap}_ran0" if b == "BGS" else q
def load(d, dp):
    z, w = L(d, "Z"), L(d, "WEIGHT"); k = (z > z0) & (z < z1) & ((w > 0) | (d == g)); a, e = np.radians(L(dp, "RA")[k]), np.radians(L(dp, "DEC")[k]); r = lib.z2d(z[k], "com")
    return np.c_[np.cos(e)*np.cos(a), np.cos(e)*np.sin(a), np.sin(e)]*r[:, None], w[k]*L(d, "WEIGHT_FKP")[k]
xg, wg = load(g, g); xr, wr = load(q, pos); r = np.arange(20, 165, 4.); t = time.time(); seed = int(os.environ.get("T004_SEED", 1)); rng = np.random.default_rng(seed)
if thin < 1: j = rng.random(len(xr)) < thin; xr, wr = xr[j], wr[j]
nr = min(len(xr), 10*len(xg))
N, N0 = lib.random_corrected(xg, wg, xr, wr, r, ncen, rng); dt = time.time()-t
T = np.load(f"{P}/data/howlett/{b}_msc.npz")[f"MSC_{b}_{cap}_data_weighted.txt"]; H = np.interp(r, T[:, 0], T[:, 1]); assert np.isin(r, T[:, 0]).all()
k = (r >= 40) & (r <= 160); os.makedirs(od, exist_ok=True)
json.dump(dict(tag=tag, n_gal=len(xg), n_ran=nr, ncen=ncen or len(xg), sum_wg=float(wg.sum()), seconds=dt, r=r.tolist(), N=N.tolist(), N_without_centre=N0.tolist(), N_published=H.tolist(), max_abs_diff_40_160=float(np.abs(N-H)[k].max())), open(f"{od}/{tag}{'_sub' if ncen else ''}{'_thin%g' % thin if thin < 1 else ''}{'_seed%d' % seed if seed != 1 else ''}.json", "w"), indent=1)
print(tag, "galaxies", len(xg), "randoms", nr, "of", len(xr), "%.0f s" % dt, "sum w", wg.sum(), "published", T[0, 2]); print("max |diff| 40-160:", np.abs(N-H)[k].max()); print(np.c_[r, N, H, N-H, N0][::3].round(4))
