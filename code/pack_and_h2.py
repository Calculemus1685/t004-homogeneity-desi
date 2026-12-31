"""Pack the per-mock files into results/mocks_packed.npz (keys SAMPLE_CLASS/quantity, first axis = seed, NaN = no value) and count the fractal half of
condition H2 (METHOD section 6: shuffled randoms, full spheres, gamma >= 0.4 in K3 for >= 95% of class c). Usage: pack_and_h2.py PROJECT_DIR"""
import glob, json, os, sys; P = sys.argv[1]; sys.path.insert(0, f"{P}/code")
import numpy as np, lib
from scipy.stats import beta
o = {}
for d in sorted(glob.glob(f"{P}/results/mocks/*_*/")):
    c = os.path.basename(d[:-1]); fs = sorted(glob.glob(d+"[0-9]*[0-9].npz")); F = [dict(np.load(f)) for f in fs]; assert [int(os.path.basename(f)[:4]) for f in fs] == list(range(len(fs))), c
    for k in sorted({k for f in F for k in f}):
        sh = next(np.shape(f[k]) for f in F if k in f); a = np.array([np.broadcast_to(f[k], sh) if k in f else np.full(sh, np.nan) for f in F], float); o[f"{c}/{k}"] = a[0] if k.startswith("r_") else a.astype(np.float32)
if o: np.savez_compressed(f"{P}/results/mocks_packed.npz", **o)
z = np.load(f"{P}/results/mocks_packed.npz"); out = {}
for c in ("c", "cL", "cLv"):
    for e in ("FRs", "FRk", "Hs_LRG1", "Hs_LRG2"):
        r = z[f"LRG_NGC_{c}/{'r_F' if e[0] == 'F' else 'r_H'}"]; g = np.array([lib.slope(r, v[:len(r)], 80, 110) for v in z[f"LRG_NGC_{c}/{e}"]]); v = g[np.isfinite(g)]; k, n = int((v >= .4).sum()), len(v)
        out[f"{c}_{e}"] = dict(n=n, at_least_0_4=k, fraction=k/n, ci95=[float(beta.ppf(.025, k, n-k+1)), float(beta.ppf(.975, k+1, n-k)) if k < n else 1.], misses={int(i): float(g[i]) for i in np.flatnonzero(g < .4)})
json.dump(dict(condition=__doc__.split("condition H2 ")[1].split(". Usage")[0], counts=out, met=bool(out["c_FRs"]["fraction"] >= .95)), open(f"{P}/results/h2_fractal_side.json", "w"), indent=1); print({k: (v["at_least_0_4"], v["n"]) for k, v in out.items()})
