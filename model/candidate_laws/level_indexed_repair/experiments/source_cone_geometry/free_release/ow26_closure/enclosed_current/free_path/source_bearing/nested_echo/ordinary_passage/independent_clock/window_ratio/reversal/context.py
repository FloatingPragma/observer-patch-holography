"""Verify source-blind calendars using both measured inlet identities at each interval."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
W = R["W"]
FITS = run_path(str(HERE.parent / "read.py"))["fits"]


def cases():
    yield from W["preparations"]()
    yield from W["samples"]()
    enrolled = json.loads(gzip.decompress((HERE/"books.json.gz").read_bytes()))
    for name,books in enrolled.items():
        donor,n,buyer = map(int,name.split("/"))
        stock,_,roster,_,_ = R["OBS"]["PREP"]["survey"]()
        for i,(u,book) in enumerate(zip([donor]*n+[buyer],books)):
            record = {"books":book,"grants":{str(u):[[0,1]]}}
            jobs,ambiguous,pay,got = R["OBS"]["decode"](record,stock,roster)
            assert not ambiguous
            last = R["OBS"]["route"](u,jobs[u])[-1]
            assert stock[last]==0
            stock[last]=1
            yield (name,i),book,pay,got


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    R["original_controls"]()
    weights = {name:{tuple(k):n for k,n in pairs} for name,pairs in
               json.loads((HERE/"context_clocks.json").read_text()).items()}
    assert weights.keys()=={"low","short","long","ray"}
    p,q = (56,"030004"),(52,"050104")
    for name,w in weights.items():
        assert min(w.values()) >= int(name in ("short","long"))
        if name=="low":
            assert w[p]==w[q]>0
        elif name=="ray":
            assert w[p]==0<w[q]
        elif name=="short":
            assert 2*w[q]==3*w[p]
        else:
            assert w[q]==3*w[p]
    # Trigger identity includes the opening inlet, even at the first receipt.
    original = json.loads(gzip.decompress((HERE.parents[2]/"books.json.gz").read_bytes()))["passage"]["books"]
    assert bytes.fromhex(original["56"])[:3].hex()=="030004"
    assert bytes.fromhex(original["52"])[2:5].hex()=="050104"
    count=0
    for label,b,pay,got in cases():
        if label==(92,):
            assert bytes.fromhex(b["52"])[36:39].hex()=="040005"
            assert bytes.fromhex(b["56"])[22:25].hex()=="040103"
        if label==("145/7/83",7):
            assert bytes.fromhex(b["56"])[6:9].hex()=="050004"
            assert bytes.fromhex(b["52"])[:3].hex()=="050104"
        if label==("110/1/52",1):
            assert bytes.fromhex(b["52"])[3:6].hex()=="030005"
            assert bytes.fromhex(b["56"])[2:5].hex()=="040103"
        rows,_=W["frontier"](b,pay,got,"both_inlets")
        for name,w in weights.items():
            assert FITS(rows,w,name in ("short","long")), (label,name)
        count+=1
    assert count==407
    print("All 407 books admit strictly positive two-inlet calendars at Q/P=3/2 and 3."
          " The equality and unbounded limiting witnesses attain the open range (1,infinity).")


if __name__=="__main__":
    main()
