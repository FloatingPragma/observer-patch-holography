"""Transfer the conditional area fit to every clock with independent purchases."""

from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FIT = run_path(str(HERE / "thirty_eight.py"))
T = run_path(str(HERE / "triangle.py"))
B, INS, BIDS = FIT["B"], FIT["INSIDE"], FIT["BIDS"]
W = B["W"]
DOC = HERE / "ranges.json.gz"


def settings(panel):
    return [s for s in B["Q"]["census"]()[3] if 0 not in INS["flags"](panel, s)[1:]]


def acquire():
    from dataclasses import replace

    work = run_path(str(W["REC"] / "work_area/acquire.py"))
    panel = B["Q"]["census"]()[0]
    sites = panel["sites"]
    bare = work["BASE"]["make_opening"](2026, True, panel)
    data = {}
    for s in sorted(settings(panel)):
        hand = bare.a.hand.copy()
        hand[sites] = s
        start = work["LAB"]["Settlement"](replace(bare.a, hand=hand)).advance()
        data["".join(map(str, s))] = [
            [work["purchase"](start, u, n, sites) for u in sites] for n in BIDS
        ]
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


def check():
    raw = gzip.decompress(DOC.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "3c802606a9abdd094a0d5f69297ab9912cb02cdc76a6ac2b486cd3dd35914bac"
    )
    if sys.argv[1:]:
        assert acquire() == raw
    panel = B["Q"]["census"]()[0]
    sites = panel["sites"]
    work = {}
    for digits, shots in json.loads(raw).items():
        s = tuple(map(int, digits))
        for n, bids in zip(BIDS, shots, strict=True):
            assert len(bids) == 4
            d = W["ruler"](panel, s, bids, n)
            work[s, n] = tuple(3 * n * d[e] for e in W["PAIRS"])
    assert len(work) == 24 * 16 and len(settings(panel)) == 24
    books = gzip.decompress(T["DOC"].read_bytes())
    assert (
        sha256(books).hexdigest()
        == "82c3bfb7f8562fc40d455aae164541a4c5d483436168291b7a06ae3725b8412f"
    )
    ordinary, probe = json.loads(books)
    events = list(W["G"]["routes"](panel, ordinary))[6:]
    surveyed = list(W["G"]["routes"](panel, probe))[6:]
    assert len(events) == 216 and events == surveyed[::73]
    common = defaultdict(Counter)
    terminals = Counter()
    for k, (path, (gate, side), last) in enumerate(events):
        relative = (side - panel["doors"][str(gate)].index(0)) % 3
        cut = (gate, relative)
        terminals[cut] += 1
        s = tuple((v + 1) % 3 for v in last)
        flags = INS["flags"](panel, s)
        if path[0] != gate or 0 in flags[1:]:
            continue
        p = T["survey"](panel, surveyed[73 * k + 1 : 73 * (k + 1)], last)
        for n in BIDS:
            q, r = divmod(n - 1, 18)
            assert work[s, n] == tuple(
                x + q * y for x, y in zip(p[r], p[-1], strict=True)
            )
        at = panel["doors"]["0"]
        i = at.index(gate)
        role = [0, at[(i + 1) % 3], gate, at[(i + 2) % 3]]
        indices = [sites.index(u) for u in role]
        edges = [
            W["PAIRS"].index(tuple(sorted((indices[a], indices[b]))))
            for a, b in W["PAIRS"]
        ]
        geometry = tuple(tuple(v[h] for h in edges) for v in p)
        common[cut][geometry, role.index(flags[0])] += 1
    assert len(terminals) == len(common) == 6 and set(terminals.values()) == {36}
    for cut, counts in common.items():
        assert counts.total() == len(counts) == 12
        assert counts == common[33, cut[1]]
        assert Counter(j for v, j in counts) == {1: 4, 2: 4, 3: 4}
    source = gzip.decompress((HERE / "budgets.json.gz").read_bytes())
    assert sha256(source).hexdigest() == B["DIGEST"]
    prices = B["surveys"](panel, json.loads(source)[1])
    for out in (1, 2):
        assert common[33, out] == Counter(
            (
                tuple(prices[s, n] for n in range(1, 19)),
                sites.index(INS["flags"](panel, s)[0]),
            )
            for s in settings(panel)
            if s[2] == out
        )
    print(
        "All 1,536 independent purchases agree with staged ranges. All six marked tables transfer."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire to repeat all purchases.")
    check()
