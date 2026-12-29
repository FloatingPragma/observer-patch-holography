"""Check both sides of each transfer without the bank or a visit index."""

from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
layout = run_path(str(HERE / "layout.py"))
SCAN, J, X, S, H, T, SIDE, DUMP = (
    layout[k] for k in ("SCAN", "J", "X", "S", "H", "T", "SIDE", "DUMP")
)
peers = run_path(str(SCAN / "read.py"))["peers"]


def load():
    return json.loads(gzip.decompress((HERE / "races.json.gz").read_bytes()))


def decode(raw, slots, flip, flip_b=False, sink_ticket=None):
    """Match directed physical contacts. A site may be both relay and listener."""
    sent, received = Counter(), Counter()
    pages = {}
    for key, words in raw.items():
        u = int(key)
        doors = peers(u)
        incoming = slots[key]
        if (u == T and flip) or (u == S[1] and flip_b):
            incoming = incoming[::-1]
        page = []
        for op in bytes.fromhex(words):
            assert 0 <= op < 6
            if op < 3:
                v = doors[op]
                sent[u, v] += 1
                page.append((u, v))
            else:
                v = incoming[op-3]
                assert v in doors
                received[v, u] += 1
                page.append((v, u))
        pages[u] = page
    if sink_ticket is not None:
        u, v = sink_ticket
        assert v not in slots[str(u)] and None in slots[str(u)]
        assert sent.pop(sink_ticket) == 1
    assert sent == received
    return pages


def inspect(pages, arm, m, n, empty):
    """Check all records except the order of the two T receipts."""
    want = defaultdict(list)

    def pay(u, v):
        want[u].append((u, v))
        want[v].append((u, v))

    if arm in ("direct", "diverted"):
        pay(J, S[1])
        pay(J, H[1])
    else:
        pay(J, H[1])
        pay(J, X)
        if arm == "return":
            pay(X, J)
        if arm != "miss":
            pay(J, S[1])

    arrived, readings = [], []
    for (path, places, spares), bits in zip(SIDE, (m, n), strict=True):
        if path == S and arm == "miss":
            continue
        turns = {place: v for k, (place, v) in enumerate(zip(places, spares, strict=True))
                 if bits & (1 << k)}
        count = 0
        for p, station in enumerate(path[1:-1], 1):
            if p in turns:
                v = turns[p]
                pay(station, v)
                if empty == v:
                    break
                pay(v, station)
                count += int(pages[v] == [(station, v), (v, station)])
            pay(station, path[p+1])
        else:
            arrived.append(path[-2])
        readings.append(count)
    if len(arrived) == 2:
        pay(T, H[-2])
        pay(H[-2], DUMP)
    assert sorted(pages[T]) == sorted(want.pop(T))
    assert {u: p for u, p in pages.items() if u != T} == want
    assert all(v == T for u, v in pages[T][:len(arrived)])
    assert sorted(arrived) == sorted(u for u, v in pages[T] if v == T)
    return readings


def verdict(panel, case):
    arm, m, n, empty = case
    records = panel["trials"]["/".join(map(str, case))]
    assert len(records) == 2
    orders = []
    for flip, (grants, raw) in enumerate(records):
        assert grants == [[0, [2]]] + ([[2, [1]]] if arm == "replacement" else [])
        pages = decode(raw, panel["slots"], flip)
        readings = inspect(pages, *case)
        orders.append(tuple(u for u, v in pages[T] if v == T))
        if not flip:
            first = readings
        assert readings == first
    if empty or arm == "miss":
        assert orders[0] == orders[1] and len(orders[0]) == 1
        return "single"
    if orders[0] != orders[1]:
        assert orders[0] == orders[1][::-1]
        earlier = sorted(orders[0], key=panel["slots"][str(T)].index)
        assert tuple(earlier) == orders[0]
        return "tie"
    return "science" if orders[0][0] == S[-2] else "reference"


def ratio_bounds(e):
    """e is the error per tie divided by the common reference extension."""
    if not 0 <= e < Fraction(1, 2):
        raise ValueError("A positive lower duration is required")
    lo = (1-2*e)/(1+2*e)
    return lo, 1/lo


def check(panels):
    assert len(panels) == 2
    cases = list(layout["trials"]())
    tally = Counter()
    for panel in panels:
        archive = panel["trials"]
        assert set(archive) == {"/".join(map(str, c)) for c in cases}
        for case in cases:
            arm, m, n, empty = case
            reading = verdict(panel, case)
            tally[arm, reading] += 1
            if reading == "single":
                continue
            sign = m.bit_count() - n.bit_count() - int(arm in ("direct", "diverted"))
            assert reading == ("tie" if not sign else "science" if sign < 0 else "reference")
            if arm == "replacement":
                genuine = archive[f"return/{m}/{n}/0"]
                copy = archive[f"replacement/{m}/{n}/0"]
                for (_, a), (_, b) in zip(genuine, copy, strict=True):
                    assert a[str(X)] != b[str(X)] and a[str(J)] != b[str(J)]
                    assert all(a.get(k) == b.get(k)
                               for k in set(a) | set(b) if int(k) not in (J, X))
        for case in [("direct", 8, 0, 0), ("direct", 15, 7, 0),
                     ("return", 0, 0, 0), ("return", 7, 7, 0)]:
            assert verdict(panel, case) == "tie"
    return tally


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check(load()))
