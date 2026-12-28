"""Compare local clock readings on single angular flights and a finite pulse train."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
import gzip
import json
from math import gcd
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PARTICLES = HERE.parents[2]
CROSS = PARTICLES / "photon/crossover"
INSTALLED = runpy.run_path(str(PARTICLES.parents[1] / "three_phase.py"))["bright"]


def load(path):
    with gzip.open(path) as f:
        return json.load(f)


def journal(books, doors, rev, u):
    events = []
    count = Counter()
    credit = 0
    for word in bytes.fromhex(books.get(str(u), "")):
        opcode = word & 7
        assert opcode < 6
        incoming = opcode >= 3
        link = (
            sorted(doors[str(u)], reverse=u in rev)[opcode - 3]
            if incoming
            else doors[str(u)][opcode]
        )
        count[incoming, link] += 1
        credit += incoming
        events.append((incoming, link, count[incoming, link], credit, word >> 3))
    return events


def clock(credit):
    answers = [k for k in range(3) if INSTALLED(0, credit, 1, k)]
    assert answers == [credit % 3]
    return credit // 3, answers[0]


def compare_singles():
    d = load(CROSS / "books.json.gz")
    copies = 0
    for s in (1940, 2027, 2011, 1835, 1913):
        for n, mark in ((28, 0), (30, 0), (32, 0), (30, 1)):
            measurements = []
            for rev in (0, 1):
                row = d["cases"][f"meter/{s}/{n}/{rev}/{mark}"]
                priorities = set(d["descending"]) | ({160} if rev else set())

                def events(u):
                    return journal(row, d["sides"], priorities, u)

                source = events(s)
                incoming = [(v, c, m) for inc, v, k, c, m in events(160) if inc]
                assert {(v, m) for v, c, m in incoming} == {(417, mark), (167, 0)}
                assert len(incoming) == 2 and {c for _, c, _ in incoming} == {1, 2}
                assert [
                    (k, c, m) for inc, v, k, c, m in events(417) if not inc and v == 160
                ] == [(1, 1, mark)]
                assert [
                    (k, c, m) for inc, v, k, c, m in events(167) if not inc and v == 160
                ] == [(1, 1, 0)]
                task = events(162)
                assert [(v, k, c, m) for inc, v, k, c, m in task if inc] == [
                    (167, 1, 1, mark),
                    (185, 1, 2, 0),
                ]
                assert (not source[0][0]) and source[0][3:] == (0, mark)
                signal = next(c for v, c, m in incoming if v == 417)
                pilot = next(c for v, c, m in incoming if v == 167)
                # Reverse priority at 160 can change its raw slot index even if order is fixed.
                # Compare decoded tickets elsewhere and physical upstream words directly.
                measurements.append(
                    (signal, pilot, {u: b for u, b in row.items() if u != "160"})
                )
            (a, p, books), (b, r, other) = measurements
            assert books == other
            assert [(a, p), (b, r)] == {
                28: [(2, 1), (2, 1)],
                30: [(2, 1), (1, 2)],
                32: [(1, 2), (1, 2)],
            }[n]
            assert (clock(a) != clock(b)) == (n == 30)
            if n == 30:
                assert (clock(a), clock(b)) == ((0, 2), (0, 1))
                assert (a - p, b - r) == (1, -1)
                copies += 1
    assert copies == 10
    return copies


def aliases(dates):
    return reduce(gcd, [abs(v - dates[0]) for v in dates[1:]], 0)


def train():
    d = load(HERE.parent / "books.json.gz")
    for w_side in range(3):
        row = d["cases"][f"divider/11/2/{w_side}"]
        emitter, ref, receiver = 2044, 2038, 2035
        origin, pilot, target = (
            journal(row, d["doors"], set(), v) for v in (emitter, ref, receiver)
        )
        pulses = {k: c for inc, v, k, c, m in origin if not inc and v == receiver}
        dates = {k: c for inc, v, k, c, m in pilot if not inc and v == receiver}
        last = 0
        joined = []
        for inc, v, k, c, m in target:
            if inc and v == ref:
                last = k
            if inc and v == emitter:
                joined.append((pulses[k], last, dates[last], c))
        assert joined == [
            (1, 2, 1, 3),
            (4, 5, 6, 8),
            (7, 8, 12, 14),
            (10, 11, 18, 19),
            (13, 12, 19, 21),
        ]
        first = list(zip(*joined[:4]))
        all_dates = list(zip(*joined))
        assert [aliases(v) for v in first] == [3, 3, 1, 1]
        assert [aliases(v) for v in all_dates] == [3, 1, 1, 1]
        assert [clock(r[0])[1] for r in joined] == [1] * 5
        assert [clock(r[3])[1] for r in joined] == [0, 2, 2, 1, 0]
        # The second difference is +1 credit. Any affine fit with uniform
        # error e has second-difference error at most 4e. The witness attains it.
        y = first[-1]
        assert y[2] - 2 * y[1] + y[0] == 1
        fit = [F(11, 4) + F(11, 2) * k for k in range(4)]
        assert max(abs(a - b) for a, b in zip(y, fit, strict=True)) == F(1, 4)
        # Anchoring the same emitters to their initial receipt gives repeated
        # distinct pulses with no intervening emitter tick in the pump-off control.
        row = d["cases"][f"reservoir/01/2/{w_side}"]
        src = journal(row, d["doors"], set(), emitter)
        witness = journal(row, d["doors"], set(), receiver)
        emission = [c for inc, v, k, c, m in src if not inc and v == receiver]
        assert len(emission) == 13
        early_equal = (1, 2) if w_side == 0 else (0, 1)
        a, b = early_equal
        assert emission[a] == emission[b]
        rec = [c for inc, v, k, c, m in witness if inc and v == emitter]
        assert rec[b] - rec[a] == 2
    return joined


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    pairs = compare_singles()
    print(
        f"{pairs} tie pairs, identical external journals and work, timing stamp changes by one dial sector."
    )
    print(
        "Emitter credit, pilot ordinal, pilot issuer credit, receiver credit:", train()
    )
