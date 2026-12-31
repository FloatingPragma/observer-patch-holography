"""Audit the two clock comparisons from the archived local words using Python alone."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "clock.py"))
R = run_path(str(HERE / "conversion.py"))
G = run_path(str(HERE / "grants.py"))
PAYERS = G["PAYERS"]
PINS = {
    "crossing": "8052d904b09f2eaf27df4ada4a46a09aecae24c977a26ac0a68058fe6cd8aa6a",
    "rates": "08a6046fedfd33c43e600ac8742878dc03514459f3f60e4caab84dfae488d19e",
}


def load(name):
    data = (HERE / (name+".json.gz")).read_bytes()
    assert sha256(data).hexdigest() == PINS[name]
    return json.loads(gzip.decompress(data))


def decode(raw):
    return bytes(b % 8 for b in bytes.fromhex(raw))


def predict(exterior, roster, hands):
    """No detector contacts besides the optional first paid door."""
    for i, targets, br in C["schedule"](exterior):
        if len(br) != 12:
            yield i, targets, None
            continue
        exact = all(lo == hi for lo, hi in br.values())
        bands = {}
        for tag, cal in (("blind", None), ("calibrated", hands)):
            feed = C["port_counts"](br, roster, cal)
            for u in targets:
                lo, hi, reserve = C["bounds"](i, feed, roster, cal, u)
                if exact:
                    assert hi-lo <= (4 if cal is None else 2) + bool(reserve)
                bands[u, tag] = (lo, hi)
        yield i, targets, (bands, exact)


def answers(pages):
    marks = {}
    for u in (516, 530):
        n = credit = 0
        for _, incoming, _ in C["groups"](u, pages[u]):
            n += sum(p == 541 for p, _, _ in incoming)
            credit += len(incoming)
            for ticket in incoming:
                marks[ticket] = n, credit
    return marks


def compare(row):
    pages = {int(u): (near, priority, decode(word))
             for u, (near, priority, word) in row["books"].items()}
    assert len(pages) == 90
    exterior = {u: p for u, p in pages.items() if u not in C["EXCLUDED"]}
    roster = {u: p[0] for u, p in pages.items()}
    hands = {u: next(b for b in pages[u][2] if b < 3) for u in C["EXCLUDED"]}
    forecasts = list(predict(exterior, roster, hands))
    marks = answers(pages)
    scored = Counter()
    seen = []
    for i, targets, result in forecasts:
        if result is None:
            assert i == 1
            scored["unbracketed"] += 1
            continue
        bands, exact = result
        current = {}
        for u, ticket in targets.items():
            n, credit = marks[ticket]
            scored["readings"] += 1
            scored["exact brackets"] += exact
            scored["third fails"] += abs(credit - 3*n) > 2
            for tag in ("blind", "calibrated"):
                lo, hi = bands[u, tag]
                assert lo <= n <= hi
                scored[tag, hi-lo] += 1
            current[u] = n
        assert abs(current[516]-current[530]) <= 1
        seen.append((current, bands))
    first, start = seen[0]
    last, stop = seen[-1]
    changes = []
    for u in (516, 530):
        delta = last[u]-first[u]
        for tag in ("blind", "calibrated"):
            a, b = start[u, tag]
            c, d = stop[u, tag]
            assert c-b <= delta <= d-a
        changes.append(delta)
    assert abs(changes[0]-changes[1]) <= 1
    return scored, changes


def arrivals(priority, word):
    return [priority[b-3] for b in decode(word) if b >= 3]


def measured(row, arm):
    roster = row["roster"]
    tape = arrivals(roster["408"][1], arm["words"]["408"])
    for u in PAYERS:
        door = roster[str(u)][0].index(408)
        assert decode(arm["words"][str(u)]).count(door) == tape.count(u)
    return tape


def local_floor(tape):
    for marker in PAYERS:
        a, b = [v for v in PAYERS if v != marker]
        points = R["prefix"](tape, a, b, marker)
        yield R["fit"](points)[1]


def verify_rates(row):
    arms = row["arms"]
    ref = measured(row, arms["base"])
    endpoints = []
    tapes = [ref]
    for i, axis in enumerate(G["AXES"]):
        anchored = []
        for sign in (-1, 1):
            t = measured(row, arms[f"{i}/{sign}"])
            end = len(ref)+sign*G["SIZE"]*sum(axis)
            assert len(t) == end and t[0] == ref[0]
            change = [t[1:end].count(v)-ref[1:].count(v) for v in PAYERS]
            assert change == [sign*G["SIZE"]*x for x in axis]
            tapes.append(t)
            if 0 in axis:
                marker = PAYERS[axis.index(0)]
                ordinals = [j for j, p in enumerate(t) if p == marker]
                stop = ordinals[ref.count(marker)-1]
                anchored.append([t[1:stop+1].count(v) for v in PAYERS])
        if anchored:
            delta = [y-x for x, y in zip(*anchored)]
            assert delta == [2*G["SIZE"]*x for x in axis]
            endpoints.append(delta)
    control = row["control"]
    base, both = (control[k] for k in ("after", "both"))
    assert not both["changed"] and base["exterior"] == both["exterior"]
    assert all(control[k]["changed"] > 0 for k in ("turn", "unit"))
    for v in ("284", "524"):
        assert base["words"][v] == both["words"][v]
    a, b = (decode(k["words"]["275"]) for k in (base, both))
    assert b.count(1) == a.count(1)+1
    assert a.translate(None, bytes([0, 1, 2])) == b.translate(None, bytes([0, 1, 2]))
    return endpoints, [f for t in tapes for f in local_floor(t)]


def check():
    scores = Counter()
    ordinary, powered, shifts = [], [], []
    for row in load("crossing"):
        result, changes = compare(row)
        scores.update(result)
        shifts.append(changes)
        _, priority, word = row["books"]["408"]
        ordinary.extend(local_floor(arrivals(priority, word)))
    for row in load("rates"):
        endpoints, floors = verify_rates(row)
        scores["third anchor"] += len(endpoints)
        powered.extend(floors)
    return dict(scores), shifts, [(len(s), min(s), max(s)) for s in (ordinary, powered)]


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
