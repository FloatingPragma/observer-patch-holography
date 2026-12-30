"""Replay the frozen preparations on the native bank and collect signed receiver pages."""
from collections import Counter
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
P = run_path(str(F["AREA"] / "common_receipts/acquire.py"))
B = P["BANK"]
MOUNT = B["BASE"]
ENG = MOUNT["LAB"]


def buy(bank, u, amount, sites, reverse=False):
    old = {v:int(bank.credit[v]+bank.debit[v]) for v in sites}
    ENG["advance_reserved"](bank,{u:amount},reverse=reverse)
    assert bank.settled and bank.funding_log[u,old[u]] == (amount,)
    return tuple(bank.words(v)[old[v]:].tobytes() for v in sites)


def query(parent, panel, amount, reverse, simultaneous, prior):
    """The full earlier science prefix and any unspent reservations survive this fork."""
    bank = ENG["reserve"](parent,{0:5+amount})
    sites = panel["sites"]
    first = [buy(bank,0,1,sites,reverse) for _ in range(5)]
    assert tuple(first) == prior[:5]
    start = int(bank.stock[panel["sink"]])
    counts = [amount] if simultaneous else [1]*amount
    payments = [buy(bank,0,n,sites,reverse) for n in counts]
    assert int(bank.stock[panel["sink"]]) == start+amount
    assert all(bank.stock[u] == 1 for u in sites)
    # Each continuation actually buys the next turn at one of the four receivers.
    next_doors = []
    for u in sites:
        extra = ENG["reserve"](bank,{u:1})
        reading = buy(extra,u,1,sites,reverse)[sites.index(u)]
        assert reading and reading[0]<3
        next_doors.append(reading[0])
    return {"payments":[[w.hex() for w in frame] for frame in payments],
            "grants":counts, "next":next_doors}


def acquire():
    answer = {}
    for name in ("plus","minus"):
        cases = {i:(door,donor,panel,amount,prior)
                 for drive,door,donor,i,panel,_,amount,prior in F["cases"]() if drive==name}
        assert len(cases) == 4
        panel = next(iter(cases.values()))[2]
        sites = panel["sites"]
        bare = MOUNT["make_opening"](2026,True,panel)
        hand = bare.a.hand.copy()
        hand[sites] = [0]*len(sites)
        opening = ENG["Settlement"](replace(bare.a,hand=hand)).advance()
        warm = tuple(B["F"]["WARM"])
        plan = json.loads((F["AREA"] / "forecast.json").read_text())["runs"][name]
        program = (*warm,*plan["payers"][:max(cases)+1])
        bank = ENG["reserve"](opening,Counter(program))
        archive = F["Q"]["read_book"](F["AREA"] / f"{name}-books.json.gz")
        prior_science = list(F["Q"]["slices"](archive))
        for n, payer in enumerate(program):
            science = buy(bank,payer,1,sites)
            assert science == prior_science[n]
            i = n-len(warm)
            if i not in cases:
                continue
            door,donor,panel,amount,prior = cases[i]
            assert payer==donor
            result = {"index":i,"science":[s.hex() for s in science]}
            for label,simultaneous in (("serial",False),("batch",True)):
                forward = query(bank,panel,amount,False,simultaneous,prior)
                reverse = query(bank,panel,amount,True,simultaneous,prior)
                assert forward == reverse
                result[label] = forward
            answer[f"{name}/{door}/{donor}"] = result
    return answer


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record writes new books.")
    raw = json.dumps(acquire(),sort_keys=True,separators=(",",":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as book:
            book.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced eight continuous prepared histories, both controls and service enumerations.")
