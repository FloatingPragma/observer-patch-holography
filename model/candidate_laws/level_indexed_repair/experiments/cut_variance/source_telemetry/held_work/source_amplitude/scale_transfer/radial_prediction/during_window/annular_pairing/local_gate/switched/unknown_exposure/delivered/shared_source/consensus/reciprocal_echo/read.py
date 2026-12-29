"""Read only paired tickets, the two source records, and each observer's own clock."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
source = run_path(str(HERE.parent / "read.py"))["source"]
books = source["reader"]
route = run_path(str(HERE / "paths.py"))["route"]
RARE = {0, 1, 4, 5}


def record(state, words, path, tip, helper, mode, wait=2):
    raw = books["book"](words)
    receipt, _, _, sends, hits, *_ = books["incidence"](state, raw)
    h0 = path[0]
    if mode == "dark":
        assert not raw
        return None
    tickets = {}
    for t, index in sends.items():
        u, side, _ = t
        v = state[u]["near"][side]
        if t in hits:
            tickets.setdefault((u, v), []).append((receipt[index], receipt[hits[t]]))
    for row in tickets.values():
        row.sort(key=lambda pair: pair[0][1])
    chain = []
    for u, v in zip(path[:-1], path[1:], strict=True):
        if mode == "muted" and u == tip:
            assert (u, v) not in tickets and (path[-2], h0) not in tickets
            return None
        row = tickets[u, v]
        assert len(row) == (2 if u == tip and mode in ("held", "late") else 1)
        out, hit = row[-1]
        if chain:
            prev = chain[-1][1]
            assert prev[0] == out[0] and prev[1] < out[1]
        chain.append((out, hit))
    send, finish = chain[0][0], chain[-1][1]
    i = path.index(tip)
    arrive, reply = chain[i - 1][1], chain[i][0]
    if mode != "bare":
        requested, arrival = tickets[tip, helper][0]
        assert arrive[1] < requested[1] < reply[1]
        replies = tickets[helper, tip]
        assert len(replies) == wait
        assert arrival[1] < replies[0][0][1] < replies[-1][0][1]
        for _, r in replies:
            assert (arrive[1] < r[1] < reply[1]) == (mode == "held")
    assert reply[2] - arrive[2] == (wait if mode == "held" else 0)
    own = [
        e for e in receipt if e[0] == h0 and send[1] < e[1] <= finish[1] and e[3] >= 3
    ]
    assert len(own) == finish[2] - send[2] and own[-1] == finish
    incoming = [e[4][0] for e in own]
    assert incoming in ([path[-2]], [path[1], path[-2]])
    # Predict before the remote traversal, using the first relay's door
    # as reconstructed from its earlier journal. Later side traffic only
    # credits this node until its single permission to spend.
    relay = state[path[1]]
    doors = (relay["near"] * 2)[relay["hand"] : relay["hand"] + 3]
    predicted = 1 + int(doors.index(h0) < doors.index(path[2]))
    assert len(own) == predicted
    return dict(
        credits=[send[2], arrive[2], reply[2], finish[2]],
        tickets=[list(x[4]) for x in (send, arrive, reply, finish)],
        inward=predicted,
        pilotWords=raw[h0].hex(),
    )


def slope(table):
    return sum(Q(table[m], 4) for m in RARE) - sum(
        Q(table[m], 12) for m in set(table) - RARE
    )


def check():
    rows = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    root = books["load"](HERE.parents[2] / "reports.json.gz")
    bins = json.loads((HERE.parent / "prefixes.json").read_text())
    gaps, samples = {}, {}
    valid = empty = 0
    for key, sites, _, _, _, opened, original in source["cases"]():
        seed, label, arm = key.split("/")
        if seed != "1500" or arm not in ("baseline", "annulus"):
            continue
        m = int(label)
        marked = books["after_source"](opened, books["book"](original["early"]))
        state = books["after_source"](
            marked, books["book"](root[key]["before"]["words"])
        )
        for y in (4, 91, 207):
            for reverse in (False, True):
                k = f"{y}/{int(reverse)}"
                path, tip, helper = route(sites, y, reverse)
                variants = rows[f"{arm}/{m}"][k]
                assert set(variants) == (
                    {"bare", "held", "late", "dark", "muted"}
                    if m == 0
                    else {"bare", "held", "late"}
                )
                readings = {}
                for mode, data in variants.items():
                    row = record(state, data, path, tip, helper, mode)
                    if row is None:
                        empty += 1
                        continue
                    valid += 1
                    readings[mode] = row
                base, held, late = (readings[x] for x in ("bare", "held", "late"))
                assert held["tickets"] == late["tickets"]
                assert base["inward"] == held["inward"] == late["inward"]
                assert held["pilotWords"] == late["pilotWords"]
                for h in set(variants["held"]) | set(variants["late"]):
                    a, b = (
                        bytes.fromhex(variants[which].get(h, ""))
                        for which in ("held", "late")
                    )
                    assert Counter(x & 7 for x in a) == Counter(x & 7 for x in b)
                gaps.setdefault((arm, k), {})[m] = base["inward"]
                if m == 0:
                    samples[f"{arm}/{k}"] = {
                        k: {f: v for f, v in row.items() if f != "pilotWords"}
                        for k, row in readings.items()
                    }
    assert valid == 576 and empty == 24
    stats = {}
    for (arm, k), values in gaps.items():
        cells = bins[arm]["commonClasses"]
        stats[f"{arm}/{k}"] = dict(
            gaps=[values[m] for m in range(16)],
            exposureSlope=str(slope(values)),
            meanInSourceCells=[
                str(sum(Q(values[m], len(c)) for m in c)) for c in cells
            ],
        )
    # Independent balanced source directions; the coefficients are per unit
    # additive change of the 16 placement probabilities.
    f = (-1, -1, 2, 2, -1, -1, 0, 0, 1, 1, -2, -2, 1, 1, 0, 0)
    f2 = (0, 0, 1, 1, 0, 0, -1, -1, -4, 0, 1, 1, 4, 0, -1, -1)
    n = {2: 1, 3: -1, 10: -1, 11: 1}
    assert sum(f) == sum(f2) == sum(n.values()) == 0
    assert all(
        sum(weights[m] for m in range(16) if m >> j & 1) == 0
        for weights in (f, f2)
        for j in range(4)
    )
    for key, row in stats.items():
        gaps = row["gaps"]
        a = sum(x * y for x, y in zip(f, gaps, strict=True))
        b = sum(v * gaps[m] for m, v in n.items())
        assert a == {"annulus/91/1": 4, "baseline/91/1": -4}.get(key, 0) and b == 0
        c = sum(x * y for x, y in zip(f2, gaps, strict=True))
        assert c == {"annulus/207/0": 4, "annulus/4/1": -4}.get(key, 0)
        row["balancedSourceAndNullSlopes"] = dict(f=a, f2=c, n=b)
        # All individual corrected readings equal the count of the one
        # terminal ticket, as checked by record() on every native window.
        assert all(sum(weights) == 0 for weights in (f, f2, n.values()))
        row["terminalTicketSlopes"] = dict(f=0, f2=0, n=0)
    return dict(completed=valid, controls=empty, results=stats, firstCase=samples)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    result = check()
    out = json.dumps(result, sort_keys=True, indent=2) + "\n"
    dest = HERE / "readings.json"
    if args.record:
        dest.write_text(out)
    assert dest.read_text() == out
    for k, row in sorted(result["results"].items()):
        print(k, row["exposureSlope"], row["meanInSourceCells"])
