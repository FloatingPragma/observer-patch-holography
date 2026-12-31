"""Identify the source under a zero-or-one promise and test its failure with two."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import islice
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "design.py"))
R = run_path(str(HERE.parent / "read.py"))
PIN = "6ffb52e4757807fffec7c5b50d8bd3bc95dabce32df08771fe4a6dcb7741dfd7"
WEIGHT = dict(zip(G["PATHS"][-1], (1, 3, 8, 21, 55)))


def load():
    data = (HERE / "source.json.gz").read_bytes()
    assert sha256(data).hexdigest() == PIN
    return json.loads(gzip.decompress(data))


def calibrate(doors, hands):
    """The unperturbed aperture positions follow from just the first paid sides."""
    zero = {}
    for path, period in zip(G["PATHS"], G["PERIODS"]):
        state = tuple(hands[u] for u in path), (0,)*len(path)
        endings = []
        for _ in range(288):
            state, sent = R["P"]["step"](path, state, doors)
            endings.append(sent)
        for group in G["TERMINALS"]:
            v = group[G["PERIODS"].index(period)]
            misses = [j for j, sent in enumerate(endings, 1) if j > 16 and v not in sent]
            assert misses == [j for j in range(17, 289) if (j-misses[0]) % period == 0]
            zero[v] = misses[0] % period
    return zero


def observe(route, terminals, zero, books, shared, turns=288, starts=range(164, 276)):
    """Link the three appointments by actual tickets. No other arm's answers."""
    following, position = {}, {}
    sequence = {v: [] for v in terminals}
    for i, v in enumerate(route):
        ref = route[i-1 if i else 1]
        trips = list(islice(R["blocks"](books, v, True), turns))
        assert len(trips) == turns
        for got, paid in trips:
            assert len(paid) == 3
            if not got:
                continue
            t = got[ref]
            assert t in shared
            if v in terminals:
                pulse = G["PATHS"][terminals.index(v)][-1]
                assert t[2] == len(sequence[v])+1
                if pulse in got:
                    assert got[pulse] in shared
                sequence[v].append(int(pulse in got))
                position[t] = len(sequence[v])
            if i+1 < len(route):
                following[t] = paid[route[i+1]]

    for k in starts:
        ticket = route[1], route[0], k
        readings = {}
        for i, v in enumerate(route):
            if v in terminals:
                j = position[ticket]
                q = G["PERIODS"][terminals.index(v)]
                offset = (i+1)//2
                assert j == k+offset
                part = sequence[v][j-q:j]
                assert len(part) == q and part.count(0) == 1
                age = q-1-part.index(0)
                readings[v] = (age+zero[v]-offset) % q
            if i+1 < len(route):
                ticket = following[ticket]
        yield tuple(readings[v] for v in terminals)


def decode(three, eight, final):
    """Only three calibrated phase positions enter. None hides one reference."""
    possible = []
    for site, value in [(None, 0), *WEIGHT.items()]:
        date = (final+value) % 144
        if three is not None and date % 3 != three:
            continue
        if eight is not None and date % 8 != eight:
            continue
        possible.append((site, date))
    return possible


def check():
    scores = Counter()
    for row in load():
        doors = {int(h): p[0] for h, p in row["roster"].items()}
        controls = {}
        for trial in row["trials"]:
            books, shared = R["tickets"]({"contacts": row["roster"]}, trial)
            hands = {u: next(b % 8 for b in bytes.fromhex(trial["words"][str(u)]) if b % 8 < 3)
                     for path in G["PATHS"] for u in path}
            zero = calibrate(doors, hands)
            records = [list(observe(route, group, zero, books, shared))
                       for route, group in zip(G["ROUTES"], G["TERMINALS"])]
            assert records[0] == records[1]
            answers = [[decode(*p) for p in panel] for panel in records]
            # Open the enrolment key only for scoring.
            x = tuple(trial["extra"])
            controls[x] = records[0]
            for panel, predicted in zip(records, answers):
                assert len(panel) == 112
                for k, (p, answer) in enumerate(zip(panel, predicted), 164):
                    if len(x) <= 1:
                        assert answer == [(x[0] if x else None, k % 144)]
                        scores["correct"] += 1
                        if not x:
                            for q, u, v, tied in ((8, None, p[1], {None, 537}),
                                                 (3, p[0], None, {None, 524, 542})):
                                assert {s for s, _ in decode(u, v, p[2])} == tied
                                scores[q] += 1
                    elif x == (275, 275):
                        assert not answer
                        scores["reject"] += 1
                    else:
                        assert x == (275, 541) and answer == [(537, (k-48) % 144)]
                        scores["alias"] += 1
        assert controls[275, 541][48:] == controls[537,][:64]
        scores["paired"] += 64
    return dict(scores)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
