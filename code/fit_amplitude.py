"""Amplitude A of the lognormal mocks, matched to Howlett et al.'s RELEASED tables at 20-40 Mpc/h only (METHOD section 6).
N_b(r) - N_a(r) is proportional to A, N_a being the Poisson mocks (centre count, random noise), so A = A0 sum[(N_H-N_a)(N_b-N_a)]/sum[(N_b-N_a)^2].
Usage: fit_amplitude.py PROJECT_DIR DIR_WITH_TRIAL_MOCKS A0 OUT.json   (trial mocks in DIR/SAMPLE_a, DIR/SAMPLE_b, estimator Hs)"""
import glob, json, sys; P, D, A0, out = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
import numpy as np
res = {}
for s, bins in (("LRG_NGC", ("LRG1", "LRG2")), ("BGS215_NGC", ("BGS",))):
    Q = {}
    for b in bins:
        r = np.load(glob.glob(f"{D}/{s}_a/*.npz")[0])["r_H"]; m = r <= 40; L = lambda c: np.array([np.load(f)[f"Hs_{b}"][m] for f in sorted(glob.glob(f"{D}/{s}_{c}/*.npz"))])
        a, l = L("a"), L("b"); t = np.load(f"{P}/data/howlett/{b}_msc.npz"); t = t[[n for n in t.files if n.endswith(f"MSC_{b}_NGC_data_weighted.txt")][0]]; N = np.interp(r[m], t[:, 0], t[:, 1])
        x = l.mean(0)-a.mean(0); y = N-a.mean(0); A = A0*(x*y).sum()/(x*x).sum()
        Q[b] = dict(A=float(A), r=r[m].tolist(), N_H=N.tolist(), N_a=a.mean(0).tolist(), N_b_at_A=(a.mean(0)+x*A/A0).tolist(), n_a=len(a), n_b=len(l)); print(b, "A %.3f" % A, "N_H", N.round(3), "mock", np.round(Q[b]["N_b_at_A"], 3))
    res[s] = dict(A=float(np.mean([v["A"] for v in Q.values()])), A0=A0, bins=Q)
res["VL5_R25"] = dict(A=res["BGS215_NGC"]["A"], note="no published table of this sample in comoving coordinates; the BGS_BRIGHT-21.5 value is used (A12)")
json.dump(res, open(out, "w"), indent=1)
