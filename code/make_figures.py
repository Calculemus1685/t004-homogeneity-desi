"""Phase 6: the figures of the paper, all from results/. Usage: make_figures.py PROJECT_DIR   -> report/figures/*.pdf"""
import json, os, sys; P = sys.argv[1]; os.makedirs(f"{P}/report/figures", exist_ok=True)
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
R = lambda f: json.load(open(f"{P}/results/{f}.json")); OUT = f"{P}/report/figures/"
BL, OR, INK, GR = "#257de0", "#f47230", "#191919", "#8a8a8a"
plt.rcParams.update({"font.size": 9, "font.family": "serif", "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .7, "legend.frameon": False, "legend.fontsize": 8, "xtick.direction": "in", "ytick.direction": "in", "pdf.fonttype": 42})
save = lambda f, n: (f.savefig(OUT+n+".pdf", bbox_inches="tight", metadata={"CreationDate": None}), plt.close(f))
D = R("exchange_data/LRG_NGC"); Z = np.load(f"{P}/results/mocks_exchange_packed.npz"); S0, H0 = "dl/full/V/1/out/plain", "com/any/nz/WF/in/wt"; PL = "/1/out/plain"
rd, rc = np.array(D["r"]["dl"]), np.array(D["r"]["com"]); band = lambda y: np.nanpercentile(y, [2.5, 50, 97.5], axis=0)
at = lambda r, y, r0: np.exp(np.interp(np.log(r0), np.log(r), np.log(y)))
def norm(r, Y, r0): return np.array([y/at(r, y, r0) for y in np.atleast_2d(Y)])

# 1 ---- density against radius, both methods, mocks, one set of axes. Radii of the second method are converted by equal sphere volume (one factor).
F = D["factor"]["J2"]; f, a = plt.subplots(figsize=(6.3, 4.3)); m = rd <= 300; rh = rc/F; R0 = 100.
for cls, col, al in (("b", OR, .28),):
    lo, me, hi = band(norm(rd, Z[f"LRG_NGC_{cls}|y:{S0}"], R0)); a.fill_between(rd[m], lo[m], hi[m], color=col, alpha=al, lw=0)
rm = rc[:Z["LRG_NGC_b|y:"+H0].shape[1]]; lo, me, hi = band(norm(rm, Z["LRG_NGC_b|y:"+H0], R0*F)); a.fill_between(rm/F, lo, hi, color=BL, alpha=.33, lw=0)
ES, EH = np.array(R("density_errors_S")["error"]), np.array(R("density_errors_H")["error"])      # leaving out one of 20 sky strips at a time
a.errorbar(rd[m], norm(rd, D["variants"][S0]["y"], R0)[0][m], yerr=ES[m], fmt="o", ms=4.2, color=OR, mec=INK, mew=.5, ecolor=INK, elinewidth=.8, capsize=1.5, capthick=.6)
k = (rh >= 40) & (rh <= 420); a.errorbar(rh[k], norm(rc, D["variants"][H0]["y"], R0*F)[0][k], yerr=EH[k], fmt="s", ms=4, color=BL, mec=INK, mew=.5, ecolor=INK, elinewidth=.8, capsize=1.5, capthick=.6)
q = R("slb_lrg_markers")["fig4c"]; r, y = np.array(q["r"]), np.array(q["y"]); g = (r > 40) & (r < 400); a.plot(r[g], y[g]/at(r, y, R0), "x", ms=5.5, color=INK, mew=1.1)
x = np.array([40, 420.]); a.plot(x, (x/R0)**-.8, ls=(0, (5, 3)), color=GR, lw=1.3)
c = norm(rm, Z["LRG_NGC_c|y:"+H0], R0*F); lo, me, hi = band(c); a.plot(rm/F, me, ls=":", color=BL, lw=1.8)
a.set(xscale="log", yscale="log", xlim=(40, 420), ylim=(.33, 2.15), xlabel="sphere radius $r$ (Mpc, luminosity distance, $H_0=70$)", ylabel="mean density inside $r$ around a galaxy,\nrelative to its value at $r=100$ Mpc")
a.set_xticks([50, 100, 200, 300, 400], ["50", "100", "200", "300", "400"]); a.set_yticks([.4, .6, .8, 1, 1.5, 2], ["0.4", "0.6", "0.8", "1", "1.5", "2"]); a.minorticks_off()
t = a.secondary_xaxis("top", functions=(lambda v: v*F, lambda v: v/F)); t.set_xscale("log"); t.set_xticks([20, 40, 60, 80, 100, 150], ["20", "40", "60", "80", "100", "150"]); t.minorticks_off(); t.set_xlabel("about the same sphere, comoving radius (Mpc/$h$)"); t.spines["top"].set_visible(True)
a.legend(handles=[Line2D([], [], marker="o", ls="", color=OR, mec=INK, mew=.5, ms=5), Line2D([], [], marker="x", ls="", color=INK, ms=5.5), plt.Rectangle((0, 0), 1, 1, color=OR, alpha=.28), Line2D([], [], marker="s", ls="", color=BL, mec=INK, mew=.5, ms=5), plt.Rectangle((0, 0), 1, 1, color=BL, alpha=.33), Line2D([], [], ls=":", color=BL, lw=1.8), Line2D([], [], ls=(0, (5, 3)), color=GR, lw=1.3)],
    labels=["galaxies, full-sphere method (our count)", "the same, as published (Sylos Labini & Antal)", "homogeneous mocks, full-sphere method, 95%", "galaxies, random-point method", "homogeneous mocks, random-point method, 95%", "fractal mocks, random-point method, median", "$r^{-0.8}$"], loc="lower left", handlelength=2.2)
save(f, "density")

# 2 ---- mechanism
f, (a, b) = plt.subplots(1, 2, figsize=(6.6, 3.1), gridspec_kw=dict(wspace=.34)); C = R("fixed_centres"); r = np.array(C["r"]); m = r <= 300; RD = R("radial_density")["LRG"]; z = np.array(RD["z"])
a.plot(z, RD["cap"]["n_com"], "s-", color=BL, ms=4, lw=1.6); a.plot(z, RD["cap"]["n_dl"], "o--", color=OR, ms=4, lw=1.6)
a.text(.565, 1.1, "per comoving volume", fontsize=8); a.text(.42, .62, "per volume in\nluminosity distance", fontsize=8); a.set(xlabel="redshift", ylabel="density of the red galaxies\n(mean over the sample = 1)", ylim=(.3, 1.7), xlim=(.4, .8))
mz = C["data"]["moving"]["mean_z"]
for q, yy in ((50, .36), (300, .36)):
    i = int(np.where(r == q)[0][0]); a.annotate("", (mz[i], .32), (mz[i], .46), arrowprops=dict(arrowstyle="-|>", color=INK, lw=.9)); a.text(mz[i]+(-.006 if q == 50 else .006), .41, f"{q} Mpc", ha="right" if q == 50 else "left", fontsize=7.5)
for o, col, lab in (("data", OR, "galaxies"), ("uniform", GR, "random points")):
    for w, ls, mk in (("moving", "-", "o"), ("fixed", "--", "s")):
        y = np.array([np.nan if t is None else t for t in C[o][w]["n"]]); b.plot(r[m], (y/at(r[m], y[m], 100.))[m], ls=ls, marker=mk, ms=3, color=col, lw=1.4, mfc=col if w == "moving" else "white", label=f"{lab}, "+("centres that fit" if w == "moving" else "same centres"))
b.set(xscale="log", xlabel="sphere radius (Mpc, luminosity distance)", ylabel="mean density, relative to 100 Mpc", ylim=(.55, 1.75)); b.set_xticks([50, 100, 200, 300], ["50", "100", "200", "300"]); b.minorticks_off(); b.legend(loc="upper right", fontsize=7, handlelength=2.4, borderaxespad=0)
a.set_title("(a)", loc="left", fontsize=9); b.set_title("(b)", loc="left", fontsize=9); save(f, "mechanism")

# 3 ---- exchange of steps, outer range
rows = [("full-sphere method as published", S0), ("comoving distance", "com/full/V"+PL), ("random points spread evenly in comoving volume", "dl/full/uCOM"+PL), ("random points with the catalogue's redshifts", "dl/full/nz"+PL), ("spheres that may cross the boundary", "dl/any/V"+PL), ("weights as in the random-point method", "dl/full/V/WF/out/plain"), None, ("random-point method as published", H0), ("luminosity distance", "dl/any/nz/WF/in/wt"), ("full spheres only", "com/full/nz/WF/in/wt"), ("sphere volume in place of random points", "com/any/V/WF/in/wt")]
f, a = plt.subplots(figsize=(3.9, 3.7)); X = R("exchange")["table"]["LRG_NGC"]; yt, yl = [], []
for i, q in enumerate(rows):
    if q is None: a.axhline(-i, color="#cccccc", lw=.7); continue
    n, v = q; e = X["J3 "+v]; b0, b1, b2, _ = e["mocks"]["LRG_NGC_b"]; pa = e["mocks"]["LRG_NGC_a"][1]; a.barh(-i, b2-b0, left=b0, height=.52, color="#c9c9c9", lw=0); a.plot([pa, pa], [-i-.3, -i+.3], color=INK, lw=1.4, ls=(0, (1.5, 1)))
    a.errorbar(e["data"], -i, xerr=e["jackknife"], fmt="o" if i < 6 else "s", ms=5.5, color=OR if i < 6 else BL, mec=INK, mew=.6, ecolor=INK, elinewidth=1); a.text(.505, -i, "com." if v.startswith("com") else "lum.", fontsize=7.5, va="center", color="#555555"); yt.append(-i); yl.append(("" if i in (0, 7) else "with ")+n)
a.set_yticks(yt, yl); a.set(xlabel="slope $\\gamma$ in the outer range (0 = homogeneous)\nlum.: 200 to 300 Mpc;  com.: %.1f to %.1f Mpc/$h$" % tuple(D["intervals"]["com"]["C3"]), xlim=(-.03, .5)); a.axvline(0, color=INK, lw=.7); a.tick_params(axis="y", length=0); a.spines["left"].set_visible(False)
a.legend(handles=[Line2D([], [], marker="o", ls="", color=OR, mec=INK, ms=5.5), Line2D([], [], marker="s", ls="", color=BL, mec=INK, ms=5.5), plt.Rectangle((0, 0), 1, 1, color="#c9c9c9"), Line2D([], [], color=INK, lw=1.4, ls=(0, (1.5, 1)))], labels=["galaxies, from the full-sphere method", "galaxies, from the random-point method", "homogeneous mocks, 95%", "unclustered mocks, median"], loc="lower center", bbox_to_anchor=(0., 1.), ncol=2, columnspacing=1.2, handletextpad=.4); save(f, "exchange")

# 4 ---- redshift range
f, a = plt.subplots(figsize=(4.9, 3.)); Q = R("vary")["variations"]; G = R("fixed_centres_ranges"); names = [("z 0.4-0.7", "0.4–0.7"), ("base", "0.4–0.8"), ("z 0.5-0.8", "0.5–0.8"), ("z 0.6-0.8", "0.6–0.8")]
for i, (n, lab) in enumerate(names):
    e = Q[n]["S"]["J3"]; lo, me, hi = e["mocks"]; a.bar(i, hi-lo, bottom=lo, width=.5, color="#c9c9c9"); a.plot([i-.25, i+.25], [me, me], color=INK, lw=1.2)
    a.errorbar(i, e["data"], yerr=e["jackknife"], fmt="o", ms=6, color=OR, mec=INK, mew=.6, ecolor=INK, elinewidth=1); a.plot(i, G[n]["J3"]["fixed"], "D", ms=5, color="white", mec=INK, mew=1.1)
a.set_xticks(range(4), [q[1] for q in names]); a.set(xlabel="redshift range of the red galaxies", ylabel=r"slope $\gamma$, 200 to 300 Mpc", ylim=(0, .62), xlim=(-.5, 3.5))
a.legend(handles=[Line2D([], [], marker="o", ls="", color=OR, mec=INK, ms=6), plt.Rectangle((0, 0), 1, 1, color="#c9c9c9"), Line2D([], [], marker="D", ls="", color="white", mec=INK, ms=5)], labels=["galaxies, full-sphere method", "homogeneous mocks, 95% and median", "galaxies, same centres at every radius"], loc="upper right"); save(f, "redshift_range")

# 5 ---- reach of the random-point method: slope against radius, LRG 0.6-0.8, whole northern cap
f, a = plt.subplots(figsize=(6., 3.7)); W = np.load(f"{P}/results/mocks_packed.npz"); B = np.load(f"{P}/results/mocks_reach_packed.npz"); r = W["LRG_NGC_b/r_H"]
from scipy.interpolate import CubicSpline
e = np.array([20, 28, 36, 44, 52, 60, 72, 84, 96, 108, 120, 132, 144, 156.]); mid = np.sqrt(e[1:]*e[:-1])
def sl(r, N): return np.array([-np.diff(np.log(np.interp(np.log(e), np.log(r), n)))/np.diff(np.log(e)) for n in np.atleast_2d(N)])
lo, me, hi = band(sl(r, W["LRG_NGC_b/Hs_LRG2"])); a.fill_between(mid, lo, hi, color=BL, alpha=.33, lw=0)
H = R("data_howlett/LRG2_NGC"); a.plot(mid, sl(H["r"], H["N"])[0], "s", ms=4.8, color=BL, mec=INK, mew=.6)
for y, ls, lw in ((W["LRG_NGC_c/Hs_LRG2"], ":", 1.9), (B["L250/H_LRG2"], "--", 1.4), (B["f20/H_LRG2"], "-.", 1.4), (B["f10/H_LRG2"], "-", 1.3)):
    g = sl(r, y[np.isfinite(y).all(1)]); a.plot(mid, np.median(g, 0), ls=ls, color=INK, lw=lw)
a.axhline(.03, color=GR, lw=.8); a.text(21, .0245, "threshold of Howlett et al., 0.03", fontsize=7.5, va="top", color="#555555")
a.set(xscale="log", yscale="log", xlim=(20, 160), ylim=(.012, 1.6), xlabel="sphere radius (Mpc/$h$, comoving)", ylabel=r"slope $\gamma$ (0 = homogeneous)"); a.set_xticks([20, 30, 50, 80, 110, 150], ["20", "30", "50", "80", "110", "150"]); a.set_yticks([.02, .05, .1, .2, .5, 1], ["0.02", "0.05", "0.1", "0.2", "0.5", "1"]); a.minorticks_off()
a.legend(handles=[Line2D([], [], ls=":", color=INK, lw=1.9), Line2D([], [], ls="--", color=INK), Line2D([], [], ls="-.", color=INK), Line2D([], [], color=INK, lw=1.3), plt.Rectangle((0, 0), 1, 1, color=BL, alpha=.33), Line2D([], [], marker="s", ls="", color=BL, mec=INK, ms=5)], labels=["fractal, all galaxies", "fractal ending at 250 Mpc/$h$", "20% of galaxies on a fractal", "10% of galaxies on a fractal", "homogeneous mocks, 95%", "galaxies, redshift 0.6–0.8"], loc="upper left", bbox_to_anchor=(1.0, 1.)); save(f, "reach")
