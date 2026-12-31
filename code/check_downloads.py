"""Verify the reduced DESI columns against the log and inspect H's released tables. Usage: check_downloads.py PROJECT_DIR OUT.json"""
import hashlib, json, os, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
R, out = sys.argv[1:3]; res = {}
log = json.load(open(f"{R}/data/download_log.json"))
def one(a):
    d, c, m = a
    with open(f"{R}/{d}/{c}.npy", "rb") as f: return hashlib.file_digest(f, "sha256").hexdigest() == m["sha256"]
jobs = [(e["reduced_dir"], c, m) for e in log for c, m in e["reduced_columns"].items() if not m.get("shared_with")]
with ThreadPoolExecutor(8) as ex: ok = list(ex.map(one, jobs))
res["columns_checked"], res["columns_ok"] = len(ok), sum(ok); res["files"] = len(log)
for e in log:
    if "ran0" in e["reduced_dir"] or e["version"] == "v1.5":
        z = np.load(f"{R}/{e['reduced_dir']}/Z.npy"); w = np.load(f"{R}/{e['reduced_dir']}/WEIGHT.npy")
        res[e["reduced_dir"]] = dict(rows=len(z), z=[float(z.min()), float(z.max())], weight=[float(w.min()), float(w.mean()), float(w.max())], zero_weight=int((w <= 0).sum()))
for t in ("BGS", "LRG1", "LRG2", "LRG3", "toy_models"):
    p = f"{R}/data/howlett/{t}_msc.npz"
    if os.path.exists(p):
        z = np.load(p); h = json.load(open(p.replace("_msc.npz", "_headers.json")))
        names = [n for n in z.files if "mock" not in n]
        res[t] = {n: dict(shape=z[n].shape, header=h[n], N_at_100=float(np.interp(100, z[n][:, 0], z[n][:, 1]))) for n in names}
        res[t]["n_mock_tables"] = len(z.files)-len(names)
json.dump(res, open(out, "w"), indent=1); print(json.dumps(res, indent=1))
