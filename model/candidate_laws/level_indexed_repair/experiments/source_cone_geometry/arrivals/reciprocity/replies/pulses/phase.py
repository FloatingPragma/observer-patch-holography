"""New openings, a second ticket route and a measurement independent of clock origin."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
P = R["P"]
PIN = "79697e4b89dbf8e537c78a622508ad68651e61937b7cbc4e7f49ab60e8a13439"


def archive():
    raw = (HERE / "phase.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    rows = json.loads(gzip.decompress(raw))
    assert [(r["seed"], r["reverse"]) for r in rows] == [
        (seed, flip) for seed in (8803, 64129) for flip in (False, True)]
    return rows


def outside(table_l, table_r, a, b, first, second):
    """What the other listeners can determine without any of 527's input tickets."""
    # The same ordinal at the two receivers is the same full issue of 527.
    k = next(i for i in range(40, 100) if (527, 524, i) in b)
    start_l = a[527, 520, k]-1
    start_r = b[527, 524, k]
    # At 609 the signal is in the intake before its matched outgoing issue.
    # At 514 it is in the intake after its matched issue, one later.
    l = table_l[tuple(first[start_l:start_l+8])]
    r = table_r[tuple(second[start_r:start_r+144])]
    return (l-r) % 8


def patterns(cells, period, probe):
    orbit = P["cycle"](cells, period)
    s = tuple(int(probe in orbit[j][1]) for j in range(period))
    lookup = {s[i:]+s[:i]: i for i in range(period)}
    assert len(lookup) == period
    return lookup


def read_one(row, key, table, long, outside_tables):
    trial = row["trials"][key]
    data = bytes.fromhex(trial["words"]["527"])
    sample = R["letters"](data, row["contacts"]["527"][1])
    start, size, n = (20, 238, 249) if long else (80, 46, 400)
    block = sample[start:start+size]
    d = table[block][0]
    predicted = P["predict"](table, block, n)
    assert "".join(c for c, t in predicted) == sample[start+size:start+size+n]
    assert d == table[sample[start+n:start+n+size]][0]

    books, shared = R["tickets"](row, trial)
    a, b, first, second, rev = R["compare"]({u: page for u, page in books.items() if u != 527}, shared, long)
    if long:
        assert d == outside(*outside_tables, a, b, first, second)
    initial = R["observations"](books, shared, a, b, start+size, n)
    combined = R["observations"](books, shared, a, R["join"](b, rev), start+size, n)
    for j in (2, 3):
        assert all(e[j] is not None for e in combined)
        assert len({e[j]-t for e, (c, t) in zip(combined, predicted)}) == 1
    return d, sum(e[3] is None for e in initial), combined


def check():
    assert P["prove"](P["LONG"], 144) == 7
    external = patterns(P["LEFT"], 8, 609), patterns(P["LONG"], 144, 514)
    short, long = Counter(), Counter()
    for row in archive():
        basic = P["calibrate"](row["reverse"])
        table = P["calibrate"](row["reverse"], True)
        base = {}
        for site in (0, *P["LEFT"], *P["RIGHT"]):
            key = f"short/{site}/{int(bool(site))}"
            _, missed, events = read_one(row, key, basic, False, external)
            short["trials"] += 1
            short["events"] += len(events)
            short["by_reverse"] += missed
        for mode in ("full", "traffic"):
            phases = set()
            buys = [(273, n) for n in range(8)] + [(h, 1) for h in P["DOORS"] if h != 273]
            for site, count in buys:
                key = f"{mode}/{site}/{count}"
                d, missed, events = read_one(row, key, table, True, external)
                if count == 0:
                    zero = d
                sign = -1 if site in P["LEFT"] else 1
                assert (d-zero) % 8 == sign*P["WEIGHT"][site]*count % 8
                if site == 273:
                    phases.add(d)
                long["trials"] += 1
                long["events"] += len(events)
                long["by_reverse"] += missed
                if mode == "full":
                    base[site, count] = events
                else:
                    ref = base[site, count]
                    assert [(e[0], e[2:]) for e in events] == [(e[0], e[2:]) for e in ref]
                    long["changed"] += sum(b[1]-a[1] != v[1]-u[1] for a, b, u, v in
                                           zip(events, events[1:], ref, ref[1:]))
                    long["compared"] += len(events)-1
            assert len(phases) == 8
    return dict(short), dict(long)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        sys.exit("Enable assertions and run without arguments.")
    print(check())
