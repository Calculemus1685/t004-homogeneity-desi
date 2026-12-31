"""Revision: jackknife errors for the points of Figure 1, i.e. for n(r) divided by its value at 100 Mpc, both methods, 20 strips in right ascension left out one at a time.
Usage: density_errors.py PROJECT_DIR OUT.json METHOD     METHOD = S | H (independent, may run side by side; each writes OUT.json with METHOD appended)"""
import json, os, sys; P, OUTFILE, M = os.path.abspath(sys.argv[1]), sys.argv[2], sys.argv[3]; sys.argv = ["exchange_data.py", P, "none"]
import re, numpy as np
sys.path.insert(0, f"{P}/code"); src = open(f"{P}/code/exchange_data.py").read().split("NOTE =")[0]; exec(compile(src, "exchange_data.py", "exec"))      # its loader, without its measurements
F = json.load(open(f"{P}/results/exchange_data/LRG_NGC.json")); v = dict(S=X.S0, H=X.H0)[M]; r0 = 100. if M == "S" else 100.*F["factor"]["J2"]
c = load("LRG_NGC"); R = c.run(v); r = R["r"]; at = lambda y: y/np.exp(np.interp(np.log(r0), np.log(r), np.log(y))); N, D = R["N"], R["D"]
old = np.array(F["variants"][v]["y"], float); k = np.isfinite(old); dev = float(np.nanmax(np.abs(R["y"][k]/old[k]-1)))
w = np.array([at((N.sum(0)-N[p])/(D.sum(0)-D[p])) for p in range(len(N)) if D[p].sum() > 0]); e = np.sqrt((len(w)-1)/len(w)*((w-w.mean(0))**2).sum(0))
json.dump(dict(variant=v, r=r.tolist(), ratio=at(R["y"]).tolist(), error=e.tolist(), patches=len(w), largest_deviation_from_exchange_data=dev), open(OUTFILE.replace(".json", f"_{M}.json"), "w"), indent=1); print(M, "deviation", dev, np.round(e, 4))
