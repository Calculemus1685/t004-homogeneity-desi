"""Print row size, row count and columns of remote DESI FITS tables from a byte-range request only."""
import io, sys, urllib.request
from astropy.io import fits
B="https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/"
for f in sys.argv[1:]:
    r=urllib.request.Request(B+f,headers={"Range":"bytes=0-57599"})
    b=urllib.request.urlopen(r,timeout=60).read()
    p=fits.Header.fromstring(b[:2880*(b[:57600].find(b"XTENSION")//2880)].decode("latin1"))
    h=fits.Header.fromstring(b[b.find(b"XTENSION"):].split(b"END"+b" "*77)[0].decode("latin1"))
    print(f,"rowbytes",h["NAXIS1"],"rows",h["NAXIS2"],[(h[f"TTYPE{i}"],h[f"TFORM{i}"]) for i in range(1,h["TFIELDS"]+1)])
    print("   other keys:",{k:v for k,v in list(p.items())+list(h.items()) if not k.startswith(("TTYPE","TFORM","NAXIS","COMMENT","HISTORY")) and k})
