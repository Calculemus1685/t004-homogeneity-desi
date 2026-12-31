"""Phase 5: every number meant for the paper, recomputed from results/ and compared with the value as it will be printed (tolerance: half a unit of the last printed digit).
Usage: check_numbers.py PROJECT_DIR      reads code/paper_claims.txt (id | printed value | expression), writes results/paper_numbers.json; exit code 1 if one differs"""
import json, sys; P = sys.argv[1]; sys.path.insert(0, f"{P}/code")
import numpy as np
class J(dict):
    """results/NAME.json on demand"""
    def __missing__(s, k): s[k] = json.load(open(f"{P}/results/{k}.json")); return s[k]
R = J(); X = R["exchange"] if True else None; iv = {"J1": "C1", "J2": "C2", "J3": "C3"}; PLAIN = "/1/out/plain"; H0 = "com/any/nz/WF/in/wt"
def T(s, j, v): return X["table"][s][f"{j} {v if v.count('/') > 2 else v+PLAIN}"]
def data(s, j, v): return T(s, j, v)["data"]
def jk(s, j, v): return T(s, j, v)["jackknife"]
def mock(s, j, v, c, k=1): m = T(s, j, v)["mocks"]; return m[[t for t in m if t.endswith("_"+c) and not (s == "VL5_R25" and "VL5z" not in t)][0]][k]
def step(s, j, k, d, f="gamma"): return X["steps"][s][j]["steps"][k][d][f]
def cross(s, c, e, f): return [q for q in R["recovery"]["crossings"] if q["sample"] == s and q["cls"] == c and q["est"] == e][0][f]
def rec(s, c, e, i, f="median"): return [q for q in R["recovery"]["table"] if (q["sample"], q["cls"], q["est"], q["interval"]) == (s, c, e, i)][0][f]
def var(n, m, i, f="data"): return R["vary"]["variations"][n][m][i][f]
def reach(c, *k):
    x = R["reach"]["classes"][c]
    for t in k: x = x[t]
    return x
HW = lambda t: R["data_howlett/"+t]; near = lambda r, x: int(np.argmin(np.abs(np.asarray(r)-x)))
def outside(s, js=("J1", "J2", "J3")):
    q = [(j, v["data"], v["mocks"][[t for t in v["mocks"] if t.endswith("_b") and ("VL5" not in t or "VL5z" in t)][0]]) for k, v in X["table"][s].items() for j in [k.split()[0]] if j in js]; return len(q), sum(not (b[0] <= d <= b[2]) for _, d, b in q)
bad = 0; out = {}
for n, line in enumerate(open(f"{P}/code/paper_claims.txt"), 1):
    line = line.strip()
    if not line or line[0] == "#": continue
    k, s, e = [t.strip() for t in line.split(" | ", 2)]; assert k not in out, f"line {n}: {k} twice"
    try: v = float(eval(e))
    except Exception as x: v = None; print(f"line {n} {k}: {type(x).__name__} {x}")
    m, _, ex = s.partition("e"); tol = .5*10.**(int(ex or 0)-(len(m.split(".")[1]) if "." in m else 0))*1.0001; ok = v is not None and abs(v-float(s)) <= tol; bad += not ok; out[k] = dict(printed=s, value=v, source=e, ok=ok)
    if not ok: print("DIFFERS %-45s printed %s, results give %s" % (k, s, v))
json.dump(out, open(f"{P}/results/paper_numbers.json", "w"), indent=1); print(len(out), "numbers checked,", bad, "differ"); sys.exit(bad > 0)
