"""Revision: is the reach of the random-point counts the same on fields that did not set the thresholds? Usage: reach_check.py PROJECT_DIR   -> results/reach_check.json, results/mocks_reach_check_packed.npz
Event "noticed", as in selfcheck_analysis.py: slope above the 97.5th percentile of the homogeneous mocks in LRG1 and in LRG2 at 80-110 Mpc/h, or in both at 110-150 Mpc/h.
Old: seeds 0-99, whose homogeneous mocks set the thresholds and whose fields the mixed catalogues share. New: seeds 100-199, new fields, new fractals; f00 has no fractal. Also the reverse: thresholds from f00, applied to the old mixed catalogues."""
import glob, json, os, sys; P = sys.argv[1]; sys.path.insert(0, f"{P}/code")
import numpy as np, lib
from scipy.stats import beta
D, F = f"{P}/results/mocks_reach_check", f"{P}/results/mocks_reach_check_packed.npz"; CL = ("f00", "f05", "f10", "f20", "f40")
if os.path.isdir(D):
    o = {}
    for c in CL:
        S = [np.load(f"{D}/{c}/{i:04d}.npz") for i in range(100, 200)]; o.update({f"{c}/{k}": np.array([s[k] for s in S]) for k in S[0].files})      # stops if one of the 100 is missing
    np.savez_compressed(F, **o)
N, Q, B = np.load(F), np.load(f"{P}/results/mocks_reach_packed.npz"), np.load(f"{P}/results/mocks_packed.npz"); rh = np.arange(20, 169, 4.); K = dict(K3=(80, 110), K4=(110, 150)); S = ("LRG1", "LRG2")
sl = lambda Y: {i: np.array([lib.slope(rh, y, *k) for y in Y]) for i, k in K.items()}; ci = lambda k, n: [float(beta.ppf(.025, k, n-k+1)) if k else 0., float(beta.ppf(.975, k+1, n-k)) if k < n else 1.]
new = {c: {b: sl(N[f"{c}/H_{b}"]) for b in S} for c in CL}; old = {c: {b: sl(Q[f"{c}/H_{b}"]) for b in S} for c in CL[1:]}; old["f00"] = {b: sl(B[f"LRG_NGC_b/Hs_{b}"]) for b in S}
thr = {n: {b: {i: float(np.percentile(d["f00"][b][i], 97.5)) for i in K} for b in S} for n, d in (("old", old), ("new", new))}
def ev(G, t):
    a = {i: np.all([G[b][i] > t[b][i] for b in S], 0) for i in K}; one = np.any([G[b][i] > t[b][i] for b in S for i in K], 0); e = a["K3"] | a["K4"]; k, n = int(e.sum()), len(e)
    return dict(n=n, noticed=k, share=k/n, ci95=ci(k, n), at_80_110=int(a["K3"].sum()), at_110_150=int(a["K4"].sum()), at_both=int((a["K3"] & a["K4"]).sum()), any_single_slope_above=int(one.sum()), median={b: {i: float(np.median(G[b][i])) for i in K} for b in S})
res = dict(rule="above threshold in LRG1 and LRG2 at 80-110, or in LRG1 and LRG2 at 110-150 Mpc/h", thresholds=thr, old_fields_old_thresholds={c: ev(old[c], thr["old"]) for c in CL}, new_fields_old_thresholds={c: ev(new[c], thr["old"]) for c in CL}, old_fields_new_thresholds={c: ev(old[c], thr["new"]) for c in CL})
# mixtures of 10% and more that are missed: is the fractal in one of the two redshift samples only? per mock: larger and smaller K3 slope of the two samples
res["missed_10_percent_and_more"] = [dict(fields=n, cls=c, seed=int(k)+(100 if n == "new" else 0), larger_K3=float(max(d[c][b]["K3"][k] for b in S)), smaller_K3=float(min(d[c][b]["K3"][k] for b in S)), smaller_below_threshold_in_both_intervals=bool(any(all(d[c][b][i][k] <= thr["old"][b][i] for i in K) for b in S)))
    for n, d in (("old", old), ("new", new)) for c in CL[2:] for k in np.flatnonzero(~np.any([np.all([d[c][b][i] > thr["old"][b][i] for b in S], 0) for i in K], 0))]
R = json.load(open(f"{P}/results/reach.json"))
for c in CL[1:]: assert abs(R["classes"][c]["seen_K3_or_K4"]-res["old_fields_old_thresholds"][c]["share"]) < 1e-9
g = R["data"]; res["galaxies"] = {b: {i: g[b][i] for i in K} for b in S}; res["galaxies_noticed"] = {n: bool(any(all(g[b][i] > t[b][i] for b in S) for i in K)) for n, t in thr.items()}; res["galaxies_any_single_slope_above"] = {n: bool(any(g[b][i] > t[b][i] for b in S for i in K)) for n, t in thr.items()}
json.dump(res, open(f"{P}/results/reach_check.json", "w"), indent=1)
print(json.dumps(thr)); [print(n, c, {k: v for k, v in e.items() if k != "median"}) for n in res if "fields" in n for c, e in res[n].items()]; print(res["galaxies_noticed"], res["galaxies_any_single_slope_above"])
