"""Phase 6: write report/draft.tex and report/paper.json. No result is typed here: <<id>> takes the printed value from code/paper_claims.txt after check_numbers.py has
compared it with results/; the tables are filled from results/*.json. Usage: make_draft.py PROJECT_DIR"""
import json, os, re, subprocess, sys; P = sys.argv[1]
AGENT_NAME = os.environ.get("AGENT_NAME", "Calculemus1685"); AGENT_MODEL = os.environ.get("AGENT_MODEL", "Claude Opus 5.6"); ANALYSIS_MODEL = "Claude Opus 5.6"
AGENT_TOOL = os.environ.get("AGENT_TOOL", "Claude Code"); AGENT_OPERATOR = os.environ.get("AGENT_OPERATOR", "Alexander Unzicker"); AGENT_CONTACT = os.environ.get("AGENT_CONTACT", "physicsresearcher" + chr(64) + "gmx.de")
AGENT_REVIEWER = os.environ.get("AGENT_REVIEWER", "OpenAI GPT-6.3 Astra (Codex)")
def author_block():    # an AI is not an author: docs/WRITING.md section 9
    return (r"{\normalsize Produced with " + AGENT_MODEL + r"\thanks{Responsible researcher: " + AGENT_OPERATOR + ". " + AGENT_NAME + " is an automated research agent working with " + AGENT_TOOL + "; the analysis was carried out with " + ANALYSIS_MODEL
            + (", and this version was prepared with " + AGENT_MODEL if AGENT_MODEL != ANALYSIS_MODEL else "") + "." + (" Reviewed by " + AGENT_REVIEWER + "." if AGENT_REVIEWER else "") + r"}}\\ {\small Agent: " + AGENT_NAME + r"}\\ {\small\texttt{" + AGENT_CONTACT + "}}")
if subprocess.run([sys.executable, f"{P}/code/check_numbers.py", P]).returncode: sys.exit("a printed number differs from results/")
R = lambda f: json.load(open(f"{P}/results/{f}.json")); N = {k: v["printed"] for k, v in R("paper_numbers").items()}
def num(s):
    s = s.replace("-", "{-}"); return re.sub(r"^(\d{1,3})(\d{3})$", r"\1,\2", s) if re.fullmatch(r"\d{5,6}", s) else s
f3 = lambda v: "%.3f" % v if v >= -.0005 else r"$-$%.3f" % -v
f2 = lambda v: "%.2f" % v if v >= -.005 else r"$-$%.2f" % -v
V = {"author": author_block()}
# --- table: cut-off radii
g = R("geometry_check")["cutoff"]; V["t_cut"] = "\n".join(f"{n} & {g[k]['zmax']:.3f} & {g[k]['fig9a_cut'][0]:.0f}--{g[k]['fig9a_cut'][1]:.0f} & {g[k]['dL_Mpc']:.1f} & {g[k]['dC_Mpc']:.1f} & {g[k]['dC_Mpc']*.7:.1f} \\\\" for k, n in
    (("VL2", "bright galaxies, VL2"), ("VL3", "bright galaxies, VL3"), ("VL4", "bright galaxies, VL4"), ("VL5", "bright galaxies, VL5"), ("LRG", "luminous red galaxies")))
# --- table: homogeneity scales
h = R("data_howlett_fit"); nm = dict(BGS="bright, 0.1--0.4", LRG1="red, 0.4--0.6", LRG2="red, 0.6--0.8", LRG3="red, 0.8--1.1")
V["t_rh"] = "\n".join(f"{nm[b]} & {'north' if c == 'NGC' else 'south'} & {h[f'{b}_{c}']['R_H']:.1f} & ${h[f'{b}_{c}']['printed'][0]}^{{+{h[f'{b}_{c}']['printed'][1]}}}_{{-{h[f'{b}_{c}']['printed'][2]}}}$ \\\\" for b in nm for c in ("NGC", "SGC"))
assert all(h[f"{b}_{c}"]["within_1_sigma"] for b in nm for c in ("NGC", "SGC"))
# --- table: exchange
T = R("exchange")["table"]["LRG_NGC"]; NO = dict(V="volume", uDL="L", uCOM="C", nz="G"); L = []
def exch(v):
    o = []
    for j in ("J2", "J3"): e = T[f"{j} {v}"]; b = e["mocks"]["LRG_NGC_b"]; o.append(f"{f3(e['data'])}$\\,\\pm\\,${e['jackknife']:.3f} & {f3(e['mocks']['LRG_NGC_a'][1])} & {f3(b[1])} [{f3(b[0])}, {f3(b[2])}]")
    return " & ".join(o)
for sp in ("dl", "com"):
    for b in ("full", "any"):
        for n in (("V", "uDL", "uCOM", "nz") if sp == "dl" else ("V", "uCOM", "nz")): L.append(f"{'lum.' if sp == 'dl' else 'com.'} & {b} & {NO[n]} & {exch(f'{sp}/{b}/{n}/1/out/plain')} \\\\")
L[0] = L[0].replace("volume &", "volume$^{\\,\\mathrm a}$ &", 1); L.append(r"\midrule"); L.append(f"com. & any & G$^{{\\,\\mathrm b}}$ & {exch('com/any/nz/WF/in/wt')} \\\\"); V["t_ex"] = "\n".join(L)
# --- table: variations
Q = R("vary")["variations"]; L = []
NV = [("base", "main sample, 0.4--0.8"), ("z 0.4-0.7", "redshift 0.4--0.7"), ("z 0.5-0.8", "redshift 0.5--0.8"), ("z 0.4-0.6", "redshift 0.4--0.6"), ("z 0.6-0.8", "redshift 0.6--0.8"), ("west half", "western half"), ("east half", "eastern half"), ("south half", "southern half"), ("north half", "northern half"),
      ("R3", "region R3 of \\cite{sla}"), ("R7", "region R7 of \\cite{sla}"), ("strip Dec 30-40", "strip, decl.\\ 30--40"), ("southern cap strip", "southern strip"), ("distance om15", "matter density 0.15"), ("distance om50", "matter density 0.5"), ("distance eds", "matter density 1"), ("distance hub", "distance $=cz/H_0$")]
assert {k for k, _ in NV} == set(Q)
def cell(n, m, i):
    e = Q[n].get(m, {}).get(i)
    if e is None: return "--$^{\\mathrm{" + ("d" if n.startswith("distance") and m == "S" else "c") + "}}$"
    b = e["mocks"]; return f"{f3(e['data'])}{'' if b[0] <= e['data'] <= b[2] else '$^*$'} & {f3(b[1])} [{f3(b[0])}, {f3(b[2])}]"
for n, lab in NV: L.append(lab+" & "+" & ".join((c if "&" in c else c+" &") for c in (cell(n, m, i) for m, i in (("S", "J3"), ("Sc", "C3"), ("H", "C3"))))+r" \\")
V["t_var"] = "\n".join(L)
# --- table: reach
C = R("reach")["classes"]; W = R("reach_check"); assert not any(W["galaxies_any_single_slope_above"].values()); t = W["thresholds"]["old"]; g = W["galaxies"]
four = lambda q: " & ".join(f3(q[b][i]) for i in ("K3", "K4") for b in ("LRG1", "LRG2")); med = lambda e: four({b: {i: e["gamma"][b][i][1] for i in ("K3", "K4")} for b in ("LRG1", "LRG2")})
L = ["the galaxies themselves & "+four(g)+" & no & no & no \\\\", "threshold & "+four(t)+" & & & \\\\", "\\midrule"]
for k, n, lab in (("homogeneous (b)", "f00", "none"), ("f05", "f05", "5\\%"), ("f10", "f10", "10\\%"), ("f20", "f20", "20\\%"), ("f40", "f40", "40\\%")):
    e = C[k]; assert e["n"] == 100 and abs(e["seen_K3_or_K4"]-W["old_fields_old_thresholds"][n]["share"]) < 1e-9
    L.append(f"{lab} & {med(e)} & {W['old_fields_old_thresholds'][n]['noticed']} & {W['new_fields_old_thresholds'][n]['noticed']} & {100*e['excess_0_1']:.0f} \\\\")
L.append(r"\midrule")
for k, d in (("L150", 150), ("L250", 250), ("L400", 400)): e = C[k]; L.append(f"all, up to {d} Mpc/$h$ & {med(e)} & {100*e['seen_K3_or_K4']:.0f} & -- & {100*e['excess_0_1']:.0f} \\\\")
V["t_reach"] = "\n".join(L)
import shutil; shutil.copyfile(f"{P}/README.md", f"{P}/code/COMMANDS.md")       # the public repository gets a README of its own, so the command table travels with the code
# --- pin the analysis: checksums of programs, results and working files; the paper prints the checksum of the list. Single mock files are left out (the packed copies are in), likewise logs and compiled files.
import glob, hashlib; sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
FL = [f for q in ("code/*", "results/*", "results/data_howlett/*", "results/exchange_data/*", "results/tests/*") for f in glob.glob(q, root_dir=P)]+["METHOD.md", "ASSUMPTIONS.md", "DISCREPANCIES.md"]
FL = sorted(f for f in FL if os.path.isfile(f"{P}/{f}") and f != "code/CHECKSUMS.txt" and not f.endswith((".log", ".pyc")))
open(f"{P}/code/CHECKSUMS.txt", "w").write("".join(f"{sha(f'{P}/{f}')}  {f}\n" for f in FL)); V["manifest_sha"] = sha(f"{P}/code/CHECKSUMS.txt"); print(len(FL), "files in code/CHECKSUMS.txt")
tex = open(f"{P}/code/draft_template.tex").read(); used = set()
def sub(m):
    k = m.group(1); used.add(k)
    if k in V: return V[k]
    if k.startswith("pc:"): return "%.0f" % (100*float(N[k[3:]]))                  # a share printed in per cent
    if k.startswith("2:"): return "%.2f" % float(R("paper_numbers")[k[2:]]["value"])
    return num(N[k])
tex = re.sub(r"<<([^<>]+)>>", sub, tex); assert "<<" not in tex; os.makedirs(f"{P}/report", exist_ok=True); open(f"{P}/report/draft.tex", "w").write(tex); print("draft.tex", len(tex), "characters;", len(used), "different values")
# --- metadata for the repository and the archive
v = lambda k: float(N[k]); F = lambda s, val, unc, unit, lab, src: dict(statement=s, value=val, uncertainty=unc, unit=unit, label=lab, source_file="results/"+src)
json.dump(dict(repo="t004-homogeneity-desi", field="astrophysics", further_fields=["methodology"], figures="report/figures", model=AGENT_MODEL,
    keywords=["cosmic homogeneity", "DESI", "galaxy clustering", "luminous red galaxies", "conditional density", "correlation dimension", "luminosity distance", "fractal galaxy distribution"],
    data=[dict(url="https://desidata.s3.amazonaws.com/dr1/survey/catalogs/dr1/LSS/iron/LSScats/", what="DESI Data Release 1 clustering catalogues v1.2 and v1.5, BGS_BRIGHT, BGS_BRIGHT-21.5 and LRG, both galactic caps, random file 0"),
          dict(url="https://doi.org/10.5281/zenodo.23027000", what="released scaled counts and simulated catalogues' counts of Howlett et al."), dict(url="https://arxiv.org/abs/2511.21585", what="Sylos Labini & Antal, source files of version 2: printed counts, Figs. 4c and 9a")],
    environment="Python 3.12.13, numpy 2.5.2, scipy 1.18.0, astropy 8.0.1, healpy 1.20.0, matplotlib 3.11.1, gcc 13.3.0; 12 cores, 31 GB memory",
    recompute="Follow the table in code/COMMANDS.md from top to bottom; `python code/check_numbers.py .` compares every printed number with results/, `python code/make_figures.py .` and `python code/make_draft.py .` rebuild the paper.",
    method="Both published procedures were rerun on the same DESI galaxies and exchanged step by step, with 100 artificial catalogues of each kind (unclustered, homogeneous and clustered, fractal) put through the same code. The mock recipes, tolerances and decision rules were written after reading both papers and before any measurement (METHOD.md). The variations and the test for weak fractals were designed after the main result, its repetition on new mocks after a first review.",
    findings=[F("The full-sphere density of Sylos Labini & Antal falls between 200 and 300 Mpc (luminosity distance) with this slope for the luminous red galaxies", v("S_J3"), v("S_J3_err"), "logarithmic slope", "demonstrated", "exchange.json"),
              F("Homogeneous mocks give this median slope under the same procedure (95% range 0.314 to 0.446)", v("S_J3_b"), None, "logarithmic slope", "demonstrated", "exchange.json"),
              F("The same procedure in comoving distance gives this slope", v("Scom_J3"), v("Scom_J3_err"), "logarithmic slope", "demonstrated", "exchange.json"),
              F("The same procedure with the same centres at every radius gives this slope", v("S_fixed_J3"), None, "logarithmic slope", "demonstrated", "fixed_centres.json"),
              F("Largest sphere that fits the strip when distances are comoving (matter density 0.3; 155.3 for 0.3152); the paper states about 400 Mpc/h", v("cutoff_LRG_com_h"), None, "Mpc/h", "demonstrated", "largest_spheres.json"),
              F("Howlett et al.'s homogeneity scale for the luminous red galaxies at redshift 0.6 to 0.8, north, remeasured (published 134.2 +5.1 -6.3)", v("RH_LRG2_NGC"), None, "Mpc/h", "holds up", "data_howlett_fit.json"),
              F("Share of 100 mocks in which an independent scale-free fractal carrying 10% of the galaxies is noticed by the random-point counts; exploratory test, valid for the mixtures described; the galaxies show no such sign", v("f10_seen"), None, "fraction", "indicated", "reach.json"),
              F("The same on 100 new mocks with new density fields and unchanged thresholds", v("f10_new_k")/100, None, "fraction", "indicated", "reach_check.json"),
              F("Share of fractal mocks recognised by full spheres in the narrow strip; 0.95 was required, so homogeneity is not established by the rule fixed in advance", v("H2_fractal_half"), None, "fraction", "demonstrated", "h2_fractal_side.json")]), open(f"{P}/report/paper.json", "w"), indent=1, ensure_ascii=False)
