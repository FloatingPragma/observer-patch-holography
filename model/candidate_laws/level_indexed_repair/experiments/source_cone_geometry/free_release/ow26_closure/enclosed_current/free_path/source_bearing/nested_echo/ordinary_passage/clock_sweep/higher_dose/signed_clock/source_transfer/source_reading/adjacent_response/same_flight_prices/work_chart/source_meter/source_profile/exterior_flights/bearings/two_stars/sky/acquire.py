"""Fork the paired target cut and measure four ordinary work columns."""
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parent/"acquire.py"))
P, A = T["P"], T["A"]
WORK = run_path(str(next(p for p in HERE.parents if p.name == "experiments")
                    /"outer_binding/local_work/acquire.py"))
HOMES = (18, 7, 35, 9)
CYCLES = ((18,9,20,39,60,87,58,85,114,83,56,35),
          (18,9,2,11,22,39,60,87,58,37,56,35))


def survey(flight, buyer, n, reverse):
    sale = A["reserve"](flight, {buyer:n})
    cut = sale.credit + sale.debit
    A["advance_reserved"](sale, {buyer:n}, reverse=reverse)
    assert sale.settled and not sale.remaining
    assert sale.funding_log[buyer,int(cut[buyer])][-1] == n
    words = {str(i): sale.words(i)[cut[i]:].tobytes().hex() for i in HOMES}
    counts = sale.sent-flight.sent
    return dict(grant=[buyer,int(cut[buyer]),n], books=words,
                counts={str(i):counts[i].tolist() for i in np.flatnonzero(counts.sum(axis=1))})


def circuit(flight, cycle, buyer, reverse):
    assert flight.stock[18] == 2 and all(flight.stock[h] <= 1 for h in cycle[1:])
    empty = [h for h in cycle if flight.stock[h] == 0]
    bank = A["reserve"](flight, {18:719, buyer:720, **{h:1 for h in empty}})
    hands = {i:int(bank.hand[i]) for i in cycle}
    rows = []
    for source, extra in ((18,719), (buyer,720)):
        start = bank.credit+bank.debit
        funds = {source:extra}
        if source == 18:
            funds.update({h:1 for h in empty})
        A["advance_reserved"](bank, funds, limit=0, reverse=reverse)
        script = []
        for _ in range(720):
            u = source
            while u in hands:
                script.append(u)
                k = hands[u]
                hands[u] = (k+1)%3
                u = int(bank.near[u,k])
        assert WORK["mounted"](bank, script) == 0
        assert all(bank.stock[i] == 1 and hands[i] == bank.hand[i] for i in cycle)
        rows.append(P["suffix"](bank,start))
    return dict(fills=empty, runs=rows)


def collect(bids=(40,720,2880)):
    prior = P["load"](HERE.parent/"books.json.gz")
    cases, roster = {}, {}

    def follow(source, name, rev):
        original = prior["pairs"][name]["7/20"]
        flight = A["reserve"](source,{7:1})
        A["advance_reserved"](flight,{7:1},limit=0,reverse=rev)
        while flight.credit[18] == source.credit[18]:
            assert not flight.settled
            flight.advance(limit=1, reverse=rev)
        start = source.credit+source.debit
        cut = flight.credit+flight.debit
        prefix = P["suffix"](flight,start)
        blank = A["reserve"](flight,{})
        blank.advance(reverse=rev)
        assert blank.settled and P["suffix"](blank,start) == original["shots"][0]["books"]
        rings = [{str(h):circuit(flight,cycle,h,rev) for h in (58,60)} for cycle in CYCLES]
        print(name, rev, int(flight.credit[18]), "rings", flush=True)
        sales = {str(n):{str(h):survey(flight,h,n,rev) for h in HOMES}
                 for n in bids}
        row = dict(prefix=prefix, blank=P["suffix"](blank,cut), sales=sales, rings=rings)
        assert cases.setdefault(name,row) == row
        if not roster:
            for i in range(flight.a.sink):
                roster[str(i)] = [flight.near[i].tolist(),flight.priority[i].tolist()]
        print(name, rev, "calibrated", flush=True)

    assert T["acquire"](follow=follow) == prior
    return dict(cases=cases, roster=roster, sink=len(roster))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    for name, bids in (("held", (5760,)), ("sky", (40,720,2880))):
        raw = json.dumps(collect(bids),sort_keys=True,separators=(",",":")).encode()
        path = HERE/(name+".json.gz")
        if sys.argv[1:] and name == "held":
            with path.open("xb") as f:
                f.write(gzip.compress(raw,mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
