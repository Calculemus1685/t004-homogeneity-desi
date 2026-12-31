"""Builds the two LRG selection grids once, before parallel workers start. Usage: make_grids.py PROJECT_DIR"""
import sys; P = sys.argv[1]; sys.path.insert(0, f"{P}/code")
import lib
lib.Survey.SPEC["LRG_SGC"] = ("LRG_SGC", "LRG_SGC", .4, .8, 398089, "nz")
for c in ("NGC", "SGC"): s = lib.survey(P, "LRG_"+c, "com", 5., 200.); print(c, s.shape, s.N)
