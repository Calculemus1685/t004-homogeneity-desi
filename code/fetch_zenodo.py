#!/usr/bin/env python
"""Fetch the measured scaled counts published with arXiv:2610.38083 (zenodo 23027000) and pack them.

Run:  python -I code/fetch_zenodo.py PROJECT_DIR
Members are read inside the tar stream, never extracted. The text files MSC_* become one .npz per tracer; the
archives are deleted after packing. zenodo robots.txt: /api/records/*/files allowed, crawl delay 10 s.
"""
import datetime, hashlib, io, json, os, re, subprocess, sys, tarfile, time
import numpy as np
ROOT = os.path.abspath(sys.argv[1]); LOG = f"{ROOT}/data/download_log_zenodo.json"
rec = {f["key"]: f for f in json.load(open(f"{ROOT}/literature/zenodo/record.json"))["files"]}
log = json.load(open(LOG)) if os.path.exists(LOG) else []
os.makedirs(f"{ROOT}/data/howlett", exist_ok=True)
for key in ("BGS", "LRG1", "LRG2", "LRG3", "toy_models"):
    k = key + ".tar.gz"
    if any(e["file"] == k for e in log): continue
    d = f"{ROOT}/data/raw/zenodo_{key}"; os.makedirs(d, exist_ok=True)
    url = f"https://zenodo.org/api/records/23027000/files/{k}/content"
    subprocess.run(["curl", "-sSfL", "--retry", "3", "-o", f"{d}/{k}", url], check=True)
    blob = open(f"{d}/{k}", "rb").read()
    assert len(blob) == rec[k]["size"] and "md5:" + hashlib.md5(blob).hexdigest() == rec[k]["checksum"]
    arr, heads, listing = {}, {}, []
    with tarfile.open(fileobj=io.BytesIO(blob)) as t:
        for m in t:
            listing.append(f"{m.size} {m.name}")
            if m.isfile() and re.search(r"(^|/)MSC_[^/]*\.txt$", m.name):
                s = t.extractfile(m).read().decode()
                name = m.name.split("/", 1)[1] if "/" in m.name else m.name
                heads[name] = s.splitlines()[0]
                arr[name] = np.loadtxt(io.StringIO(s))
    np.savez_compressed(f"{ROOT}/data/howlett/{key}_msc.npz", **arr)
    json.dump(heads, open(f"{ROOT}/data/howlett/{key}_headers.json", "w"), indent=0)
    open(f"{ROOT}/data/howlett/{key}_listing.txt", "w").write("\n".join(listing) + "\n")
    z = np.load(f"{ROOT}/data/howlett/{key}_msc.npz")
    assert all(np.array_equal(z[n], arr[n], equal_nan=True) for n in arr)
    log.append(dict(url=url, file=k, bytes=len(blob), sha256=hashlib.sha256(blob).hexdigest(), md5_matches_zenodo=True,
        retrieved=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"), members=len(listing), msc_files=len(arr), raw_deleted=True))
    json.dump(log, open(LOG, "w"), indent=1)
    os.remove(f"{d}/{k}"); os.rmdir(d)
    print("ok", k, len(listing), "members", len(arr), "MSC tables", flush=True)
    time.sleep(10)
