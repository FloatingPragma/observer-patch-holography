"""Four combined purchases at each of the three previously surveyed receipts."""
from collections import Counter
from pathlib import Path
from runpy import run_path
import sys
import json
import gzip

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE/"acquire.py"))
A, P, T = S["A"], S["P"], S["T"]


def acquire():
    paired = P["load"](HERE.parents[1]/"books.json.gz")
    train = P["load"](HERE.parents[1]/"repeated/books.json.gz")
    previous = P["load"](HERE.parent/"transfer.json.gz")
    cases = {}

    def follow(source, name, rev):
        bank = source
        rows = {}
        for j, buyer in enumerate((7,20)*4):
            shot = train["pairs"][name]["train"]["shots"][j]
            bank = A["reserve"](bank, {buyer:1})
            start = bank.credit+bank.debit
            assert shot["grant"] == [buyer,int(start[buyer]),1]
            A["advance_reserved"](bank, {buyer:1}, limit=0, reverse=rev)
            if j in (1,6,7):
                goal = {1:58,6:64,7:65}[j]
                assert bank.credit[18] == goal-1
                while bank.credit[18] < goal:
                    assert not bank.settled
                    bank.advance(limit=1,reverse=rev)
                prior = previous[name][str(goal)]
                assert P["suffix"](bank,start) == prior["prefix"]
                assert bank.stock[18] == 2 and bank.stock[9] == 1
                dates = {str(h):[int(bank.credit[h]),int(bank.debit[h])]
                         for h in S["OUT"]+S["IN"]}
                arms = [S["purchase"](bank, x+y, rev, True)
                        for x in (Counter({18:8}), Counter({7:3,35:3,20:1,2:1}))
                        for y in (Counter({9:8}), Counter({7:1,35:1,20:3,2:3}))]
                rows[str(goal)] = dict(dates=dates,arms=arms)
            bank.advance(reverse=rev)
            assert bank.settled and P["suffix"](bank,start) == shot["books"]
        assert cases.setdefault(name,rows) == rows

    assert T["acquire"](follow=follow) == paired
    return cases


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record writes once.")
    raw = json.dumps(acquire(),sort_keys=True,separators=(",",":")).encode()
    path = HERE/"later.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("The two service orders agree on all 36 purchases.")
