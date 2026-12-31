"""BGS_BRIGHT and BGS_BRIGHT-21.5 randoms share sky positions row by row. Where RA, DEC and NTILE are identical, delete the
second copy and record it in the log. Usage: dedupe_randoms.py PROJECT_DIR"""
import json, os, sys
import numpy as np
R = sys.argv[1]; L = f"{R}/data/download_log.json"; log = json.load(open(L)); by = {e["reduced_dir"]: e for e in log}
for cap in ("NGC", "SGC"):
    a, b = f"data/desi/v1.5/BGS_BRIGHT_{cap}_ran0", f"data/desi/v1.5/BGS_BRIGHT-21.5_{cap}_ran0"
    if a not in by or b not in by: print(cap, "not complete yet"); continue
    for c in ("RA", "DEC", "NTILE"):
        q = f"{R}/{b}/{c}.npy"
        if not os.path.exists(q): continue
        same = np.array_equal(np.load(f"{R}/{a}/{c}.npy", mmap_mode="r"), np.load(q, mmap_mode="r")); print(cap, c, "identical" if same else "DIFFERENT")
        if same: os.remove(q); by[b]["reduced_columns"][c]["shared_with"] = a
json.dump(log, open(L, "w"), indent=1)
