"""Price the two remaining endpoints of observed same-door returns."""
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent/"forecast.py"))
F = P["F"]


def make():
    data,roster,stocks,hands,old,_ = P["P"]["inputs"]()
    s,h,_ = F["prepare"](97,data,roster,stocks,hands)
    F["update"](s,h,old["books"]["97"]["flights"]["0"],{0:1})
    # Previous independent bid at 388 on this exact opening.
    prices = json.loads(gzip.decompress((HERE.parent/"books.json.gz").read_bytes()))
    bids = prices["books"]["97"]["opening"]
    assert bids[0] == {} and len(bytes.fromhex(bids[1]["388"])) == 1
    s[388] = 0
    saved_roster = {int(u):v for u,v in prices["roster"].items()}
    assert all(u not in roster or roster[u]==v for u,v in saved_roster.items())
    roster.update(saved_roster)
    out = {}
    for k in P["BIDS"]:
        opening = prices["books"]["97"]["bids"][str(k)]
        def debits(u):
            return F["BASE"]["tickets"](opening[str(u)],roster,data["sink"])[1]
        source = debits(5)
        values = {}
        for u in (7,16,33,52):
            local = debits(u) if u in (7,52) else P["counts"](u,k,s,h,roster,data["sink"])
            values[str(u)] = source[5]+local[u]-source[u]-local[5]
        out[str(k)] = values
    return out


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--freeze"]):
        raise SystemExit("Enable assertions. Use --freeze only to create the forecast.")
    forecast = make()
    raw = json.dumps(forecast,indent=2,sort_keys=True)+"\n"
    path = HERE/"forecast.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            out.write(raw)
    assert path.read_text()==raw
    for k,row in forecast.items():
        print(k, row)
