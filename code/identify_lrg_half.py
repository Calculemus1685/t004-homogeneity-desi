"""Which half of the LRG catalogue does arXiv:2511.21585 use? Its Table 4 lists R25 206392, R3 61218, R7 19723.
Counts even and odd rows (0-based) of both catalogue versions. Usage: identify_lrg_half.py PROJECT_DIR OUT.json"""
import json, sys
import numpy as np
P, out = sys.argv[1:3]; REG = dict(R25=(127, 225, -7, 3), R3=(195, 229, -3, 5), R7=(130, 142, -3, 5)); res = dict(paper=[206392, 61218, 19723], z_range=[.4, 1.1], found={})
for v in ("v1.2", "v1.5"):
    ra, de, z = [np.load(f"{P}/data/desi/{v}/LRG_NGC_dat/{c}.npy") for c in ("RA", "DEC", "Z")]; i = np.arange(len(ra)); k = (z > .4) & (z < 1.1)
    for n, h in dict(even=i % 2 == 0, odd=i % 2 == 1).items():
        c = [int((k & h & (ra >= a) & (ra < b) & (de >= p) & (de < q)).sum()) for a, b, p, q in REG.values()]; res["found"][f"{v} {n} rows"] = c; print(v, n, c, "paper minus found", np.subtract(res["paper"], c))
json.dump(res, open(out, "w"), indent=1)
