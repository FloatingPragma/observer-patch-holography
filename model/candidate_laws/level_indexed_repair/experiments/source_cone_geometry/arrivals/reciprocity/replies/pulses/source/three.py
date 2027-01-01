"""Identify time modulo 144 and a source with three independently phased signals."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import islice
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "three_design.py"))
R = run_path(str(HERE.parent / "read.py"))
ramp = run_path(str(HERE / "fringes.py"))["ramp"]
Q, H = 144, 55
ARMS = G["PATHS"]
CONTACTS = G["INPUTS"] + G["WITHHELD"]
OFFSETS = {u: (i+1)//2 for route in G["ROUTES"] for i, u in enumerate(route)}
OWNER = {u: i for i, path in enumerate(ARMS) for u in path}
PIN = "59e5861bf0ac6fc9f20fd1bfa1e22c6792aab5b319203285cd456b1035615650"


def load():
    data = (HERE / "three.json.gz").read_bytes()
    assert sha256(data).hexdigest() == PIN
    rows = json.loads(gzip.decompress(data))
    assert [(r["seed"], r["reverse"]) for r in rows] == [(s, f) for s, f, _ in G["SETTINGS"]]
    return rows


def delays(extra):
    return tuple(sum(w*extra.count(u) for u, w in zip(path, G["WEIGHTS"])) for path in ARMS)


def relative(positions):
    return tuple((p-positions[0]) % Q for p in positions[1:])


def table():
    result = {}
    for case in G["MENU"]:
        signature = relative(tuple(-x for x in delays(case)))
        assert signature not in result
        result[signature] = case
    assert len(result) == 136
    return result


def tagged(doors):
    # Keep two exits facing the same receiver distinguishable.
    return {u: tuple(v if v in OWNER or v == 2560 else (v, u) for v in doors[u])
            for u in OWNER}


def calibration(doors, hands):
    """First directions alone predict the unperturbed periodic words."""
    blank = {}
    for path in ARMS:
        state = tuple(hands[u] for u in path), (0,)*len(path)
        reports = []
        for _ in range(2*Q):
            state, paid = R["P"]["step"](path, state, doors)
            reports.append(paid)
        for key in CONTACTS:
            if key[1] in path:
                blank[key] = tuple(int(key not in payments) for payments in reports[Q:])
    return blank


def appointments(books, shared):
    words = {key: [] for key in CONTACTS}
    follow = {}
    for route in G["ROUTES"]:
        for i, u in enumerate(route):
            ref = route[i-1 if i else 1]
            # Both routes share the first intake and then fork at 375.
            if i == 0 and route != G["ROUTES"][0]:
                continue
            for got, paid in islice(R["blocks"](books, u, True), G["TURNS"]):
                assert len(paid) == 3
                if not got:
                    continue
                t = got[ref]
                assert t in shared
                if i+1 < len(route):
                    v = route[i+1]
                    follow[t, v] = paid[v]
                if i == 1 and route != G["ROUTES"][0]:
                    continue
                for key in CONTACTS:
                    if key[0] == u:
                        payer = key[1]
                        assert t[2] == len(words[key])+1
                        if payer in got:
                            assert got[payer] in shared
                        words[key].append(int(payer not in got))
    for k in G["TICKETS"]:
        stops = {}
        for route in G["ROUTES"]:
            ticket = (375, 370, k)
            for i, u in enumerate(route):
                assert ticket[2] == k+OFFSETS[u]
                stops[u] = ticket[2]
                if i+1 < len(route):
                    ticket = follow[ticket, route[i+1]]
        views = {}
        for key, word in words.items():
            stop = stops[key[0]]
            assert 62 <= stop-Q and stop <= len(word)
            views[key] = tuple(word[stop-Q:stop])
        yield views


def decode(phases, lookup):
    """Three positions. No intake numbers, source labels or additional payers."""
    source = lookup[relative(phases)]
    dates = {(p+w) % Q for p, w in zip(phases, delays(source))}
    assert len(dates) == 1
    return dates.pop(), source


def positions(view, zero):
    phases = []
    for key in G["INPUTS"]:
        a = ramp(view[key])
        assert a is not None and sum(view[key]) == H
        phases.append(((a-zero[key])*H-OFFSETS[key[0]]) % Q)
    return tuple(phases)


def predict(date, source, blank):
    totals = delays(source)
    for u, v in G["WITHHELD"]:
        index = (date+OFFSETS[u]-totals[OWNER[v]]) % Q
        expected = blank[u, v]
        yield (u, v), expected[index:]+expected[:index]


def check():
    scores = Counter()
    lookup = table()
    for row, (_, _, cases) in zip(load(), G["SETTINGS"]):
        doors = {int(h): pair[0] for h, pair in row["contacts"].items()}
        contacts = tagged(doors)
        blanks = {}
        seen = []
        for trial in row["trials"]:
            books, shared = R["tickets"](row, trial)
            hands = {h: doors[h].index(next(t[1] for t in books[h] if t[0] == h)) for h in OWNER}
            blank = calibration(contacts, hands)
            zero = {key: ramp(blank[key]) for key in G["INPUTS"]}
            answers = []
            for view in appointments(books, shared):
                phase = positions({k: view[k] for k in G["INPUTS"]}, zero)
                date, source = decode(phase, lookup)
                for key, expected in predict(date, source, blank):
                    assert view[key] == expected
                    scores["withheld_bits"] += Q
                answers.append((date, source, view))
            # Only scoring sees the enrolment key and the starting ticket.
            extra = tuple(trial["extra"])
            seen.append(extra)
            assert len(answers) == len(G["TICKETS"])
            for k, (date, source, view) in zip(G["TICKETS"], answers):
                if not extra:
                    blanks[k] = view
                if extra == G["HEADS"]:
                    assert date == (k-1) % Q and source == ()
                    scores["alias"] += 1
                    if k-1 in blanks:
                        assert view == blanks[k-1]
                        scores["paired"] += 1
                else:
                    assert date == k % Q and source == extra
                    scores["joint"] += 1
        assert seen == [*cases, G["HEADS"]]
    return dict(scores)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
