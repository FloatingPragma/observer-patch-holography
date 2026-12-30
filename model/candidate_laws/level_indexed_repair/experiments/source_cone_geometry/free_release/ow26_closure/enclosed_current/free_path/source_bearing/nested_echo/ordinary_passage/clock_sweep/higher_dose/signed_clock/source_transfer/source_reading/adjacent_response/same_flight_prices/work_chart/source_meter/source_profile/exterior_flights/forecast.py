"""Predict two full free paths from every independently prepared source mixture."""
from itertools import product
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE=Path(__file__).resolve().parent
P=run_path(str(HERE.parent/"forecast.py"))
LAUNCHES=(7,52)
DONORS=(5,12,25)
POSITIVE=((3,3,0,0,0),(4,1,1,0,0))
NEGATIVE=((0,2,0,0,0),(1,0,1,0,0))
EQUIVALENT=(4,0,1,0,1)


def label(load):
    return ",".join(map(str,load))


def make():
    start,hand,roster,sink,_=P["PRIOR"]["input_opening"]()
    ordinary=P["PRIOR"]["BASE"]["BASE"]["local_route"]
    cases=[(*p,0,0) for p in product(range(6),repeat=3)]+[(*P["CONTROL"],0),EQUIVALENT]
    forecast={}
    for load in cases:
        _,s,h=P["settle"](load[:4],start,hand,roster,sink)
        if load[4]:
            _,_,s,h=P["PRIOR"]["OLD"]["after_purchase"](27,load[4],s,h,roster,sink)
        forecast[label(load)]={str(u):ordinary(u,roster,sink,s,h) for u in LAUNCHES}
    assert forecast[label(EQUIVALENT)]==forecast[label(POSITIVE[0])]
    return forecast


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--freeze"]):
        raise SystemExit("Enable assertions. --freeze creates the forecast once.")
    targets=make()
    raw=json.dumps(targets,separators=(",",":"),sort_keys=True).encode()
    path=HERE/"forecast.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes())==raw
    print(len(targets),"preparations and",sum(map(len,targets.values())),"complete outside probe forecasts.")
