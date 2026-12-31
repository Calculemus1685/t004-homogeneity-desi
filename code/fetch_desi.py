#!/usr/bin/env python
"""Download the DESI DR1 clustering catalogues, reduce them to the needed columns, verify, log.

Run:  python -I code/fetch_desi.py PROJECT_DIR
Route: AWS Open Data bucket `desidata`, named by https://data.desi.lbl.gov/doc/access/ as an exact mirror
of the NERSC release. (robots.txt on data.desi.lbl.gov disallows automated access to /public/.)

For each file: download into its own new directory -> size and SHA-256 against DESI's published sha256sum list ->
write one .npy per column -> re-read and compare every value with the raw file -> delete the raw file -> log.
A file whose reduced copy is already logged as verified is skipped, so the script can be restarted.
"""
import datetime, hashlib, json, os, shutil, subprocess, sys, threading
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.io import fits

ROOT = os.path.abspath(sys.argv[1])
BASE = "https://desidata.s3.amazonaws.com/dr1/survey/catalogs/dr1/LSS/iron/LSScats/"
LOG = f"{ROOT}/data/download_log.json"
F8, F4, I2, I8, S1 = "<f8", "<f4", "<i2", "<i8", "S1"
W = dict(WEIGHT=F4, WEIGHT_FKP=F4, WEIGHT_COMP=F4, WEIGHT_SYS=F4, WEIGHT_ZFAIL=F4, FRAC_TLOBS_TILES=F4)
POS = dict(RA=F8, DEC=F8, Z=F8)
FLUX = dict(flux_g_dered=F4, flux_r_dered=F4)
DAT = {**POS, **W, "NX": F4, "NTILE": I2, "PHOTSYS": S1, "TARGETID": I8}
RAN = {**POS, **W, "NTILE": I2, "PHOTSYS": S1}
RAN_SMALL = {**POS, "WEIGHT": F4, "WEIGHT_FKP": F4, "NTILE": I2}

jobs = []
for v in ("v1.5", "v1.2"):
    for cap in ("NGC", "SGC"):
        jobs.append((v, f"BGS_BRIGHT_{cap}_clustering.dat.fits", {**DAT, **FLUX}))
        jobs.append((v, f"LRG_{cap}_clustering.dat.fits", DAT))
        if v == "v1.5":
            jobs.append((v, f"BGS_BRIGHT-21.5_{cap}_clustering.dat.fits", {**DAT, **FLUX}))
for cap in ("NGC", "SGC"):
    jobs.append(("v1.5", f"LRG_{cap}_0_clustering.ran.fits", RAN))
for cap in ("SGC", "NGC"):
    jobs.append(("v1.5", f"BGS_BRIGHT_{cap}_0_clustering.ran.fits", {**RAN, **FLUX}))
    jobs.append(("v1.5", f"BGS_BRIGHT-21.5_{cap}_0_clustering.ran.fits", RAN_SMALL))

official = {}
for v in ("v1.2", "v1.5"):
    for line in open(f"{ROOT}/data/checksums/dr1_survey_catalogs_dr1_LSS_iron_LSScats_{v}.sha256sum"):
        h, n = line.split()
        official[v, os.path.basename(n)] = h

lock, budget = threading.Lock(), threading.Condition()
RAW_MAX, raw_now = 2.4e9, [0.0]   # bytes of raw files allowed on disk at once


def sha(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def load_log():
    return json.load(open(LOG)) if os.path.exists(LOG) else []


def run(job):
    v, name, cols = job
    with lock:
        if any(e.get("version") == v and e["file"] == name and e.get("reduced_verified") for e in load_log()):
            return f"skip {v}/{name}"
    url = f"{BASE}{v}/{name}"
    head = subprocess.run(["curl", "-sSIf", url], capture_output=True, text=True, check=True).stdout
    size = int([l for l in head.lower().splitlines() if l.startswith("content-length")][0].split()[1])
    with budget:
        budget.wait_for(lambda: raw_now[0] == 0 or raw_now[0] + size <= RAW_MAX)
        raw_now[0] += size
    rawdir = f"{ROOT}/data/raw/{v}_{name[:-5]}"
    try:
        if shutil.disk_usage(ROOT).free < size + 3e9:
            raise RuntimeError("less than 3 GB would remain free")
        os.makedirs(rawdir, exist_ok=True)
        raw = f"{rawdir}/{name}"
        subprocess.run(["curl", "-sSf", "--retry", "5", "-C", "-", "-o", raw, url], check=True)
        got, digest = os.path.getsize(raw), sha(raw)
        if got != size or digest != official[v, name]:
            raise RuntimeError(f"{v}/{name}: size {got}/{size}, sha256 {digest} != DESI list")
        out = f"{ROOT}/data/desi/{v}/" + name.replace("_clustering.dat.fits", "_dat").replace("_0_clustering.ran.fits", "_ran0")
        os.makedirs(out, exist_ok=True)
        red = {}
        with fits.open(raw, memmap=True) as hd:
            t, n = hd["LSS"].data, hd["LSS"].header["NAXIS2"]
            for c, ty in cols.items():
                src = np.asarray(t[c])
                a = np.char.encode(src, "ascii").astype(S1) if ty == S1 else src.astype(ty)
                np.save(f"{out}/{c}.npy", a)
                b = np.load(f"{out}/{c}.npy")
                assert len(b) == n
                if ty == S1:
                    assert (b == a).all()
                elif ty == F4:   # single precision: relative rounding only
                    assert np.isfinite(src).all() == np.isfinite(b).all()
                    ok = np.isfinite(src)
                    assert np.all(np.abs(b[ok] - src[ok]) <= 1.2e-7 * np.abs(src[ok]) + 1e-37), c
                else:
                    assert np.array_equal(b, src), c
                red[c] = dict(dtype=ty, bytes=os.path.getsize(f"{out}/{c}.npy"), sha256=sha(f"{out}/{c}.npy"))
        entry = dict(url=url, version=v, file=name, bytes=got, sha256=digest, sha256_matches_desi_list=True,
                     retrieved=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"), rows=n,
                     reduced_dir=os.path.relpath(out, ROOT), reduced_columns=red, reduced_verified=True, raw_deleted=True)
        shutil.rmtree(rawdir)
        with lock:
            log = [e for e in load_log() if not (e.get("version") == v and e["file"] == name)] + [entry]
            json.dump(log, open(LOG + ".tmp", "w"), indent=1)
            os.replace(LOG + ".tmp", LOG)
        return f"ok {v}/{name} rows={n}"
    finally:
        with budget:
            raw_now[0] -= size
            budget.notify_all()


bad = 0
with ThreadPoolExecutor(4) as ex:
    futs = [ex.submit(run, j) for j in jobs]
    for j, f in zip(jobs, futs):
        try:
            print(f.result(), flush=True)
        except Exception as e:
            bad += 1
            print("FAILED", j[0], j[1], type(e).__name__, e, flush=True)
sys.exit(bad > 0)
