"""Six separate buyers and two eight-grant substitutions at the first receipt."""
from collections import Counter
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE.parent/"acquire.py"))
P, A, T = S["P"], S["A"], S["T"]
OUT, IN = (7, 35, 20, 2), (18, 9)


def purchase(flight, grants, reverse, small=False):
    bank = A["reserve"](flight, grants)
    start = bank.credit + bank.debit
    A["advance_reserved"](bank, grants, reverse=reverse)
    assert bank.settled and not bank.remaining
    admitted = []
    for h, n in grants.items():
        v = int(start[h])
        assert bank.funding_log[h, v][-1] == n
        admitted.append([h, v, n])
    if small:
        words = P["suffix"](bank, start)
        pulse = T["pair"](bank, (20,), reverse)["shots"][0]
        return dict(grants=admitted, books=words, pulse=pulse)
    counts = bank.sent-flight.sent
    words = {str(h): bank.words(h)[start[h]:].tobytes().hex() for h in OUT+IN}
    return dict(grants=admitted, books=words,
                counts={str(i):counts[i].tolist() for i in np.flatnonzero(counts.sum(axis=1))})


def acquire(second=False):
    old = P["load"](HERE.parent/"held.json.gz")
    paired = P["load"](HERE.parents[1]/"books.json.gz")
    cases = {}

    def follow(source, name, rev):
        flight = A["reserve"](source, {7:1})
        A["advance_reserved"](flight, {7:1}, limit=0, reverse=rev)
        while flight.credit[18] == source.credit[18]:
            assert not flight.settled
            flight.advance(limit=1, reverse=rev)
        prior = old["cases"][name]
        assert P["suffix"](flight, source.credit+source.debit) == prior["prefix"]
        start = flight.credit+flight.debit
        blank = A["reserve"](flight, {})
        blank.advance(reverse=rev)
        assert blank.settled and P["suffix"](blank, start) == prior["blank"]
        assert [int(flight.stock[i]) for i in IN] == [2,1]
        assert all([flight.near[i].tolist(),flight.priority[i].tolist()] ==
                   old["roster"][str(i)] for i in range(flight.a.sink))
        if second:
            blocks = {}
            for h, w in zip(IN, ((3,3,1,1), (1,1,3,3)), strict=True):
                blocks[h] = [Counter({h:8}), Counter(dict(zip(OUT,w,strict=True)))]
            controls = {str(h):[purchase(flight, a+a, rev, True) for a in blocks[h]] for h in IN}
            controls["both"] = [purchase(flight, a+b, rev, True)
                                for a in blocks[18] for b in blocks[9]]
            assert cases.setdefault(name, controls) == controls
            return
        tests = {}
        for h, weights in zip(IN, ((3,3,1,1), (1,1,3,3)), strict=True):
            tests[str(h)] = [purchase(flight, grants, rev, True) for grants in
                             ({h:8}, dict(zip(OUT, weights, strict=True)))]
        sales = {str(h):purchase(flight, {h:4320}, rev) for h in OUT+IN}
        dates = {str(h):[int(flight.credit[h]), int(flight.debit[h])] for h in OUT+IN}
        row = dict(dates=dates, tests=tests, sales=sales)
        assert cases.setdefault(name, row) == row
        print(name, rev, dates, flush=True)

    assert T["acquire"](follow=follow) == paired
    return cases


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--second"]):
        raise SystemExit("Enable assertions. --record creates both files. --second adds the follow-up.")
    for second in (False,True):
        if not second and sys.argv[1:] == ["--second"]:
            continue
        raw = json.dumps(acquire(second),sort_keys=True,separators=(",",":")).encode()
        path = HERE/("second.json.gz" if second else "books.json.gz")
        if sys.argv[1:]:
            with path.open("xb") as f:
                f.write(gzip.compress(raw,mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print("Both orders agree.",path.name)
