"""Independent two-body controls and an application to actual receiver journals."""

from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent


def root(v):
    n, d = isqrt(v.numerator), isqrt(v.denominator)
    assert n * n == v.numerator and d * d == v.denominator
    return F(n, d)


def coast(h, p, span, unit_l, unit_r):
    distance = span * p / h
    lhs = (span + distance) / unit_l
    rhs = (span - distance) / unit_r
    assert lhs > 0 and rhs > 0
    return root(lhs / rhs)


def impact(m, initial, beam, span0, span1, unit_l, unit_r):
    # Construct 4-momenta independently, by solving the outgoing target's
    # mass shell for the energy going backwards. No inferred mass ratio inputs.
    h = m * (initial + 1 / initial) / 2
    p = m * (initial - 1 / initial) / 2
    returned = beam * (h - p) / (h + p + 2 * beam)
    h1, p1 = h + beam - returned, p + beam + returned
    assert h1 * h1 - p1 * p1 == h * h - p * p == m * m
    return coast(h1, p1, span1, unit_l, unit_r) - coast(h, p, span0, unit_l, unit_r)


def ideal():
    results = []
    for beam, unit_l, unit_r in [(F(3, 7), F(9, 4), F(1)), (F(5, 3), F(5), F(16, 5))]:
        a = impact(F(2), F(1, 2), beam, F(11), F(5), unit_l, unit_r)
        b = impact(F(5), F(3, 2), beam, F(3), F(13), unit_l, unit_r)
        assert a > 0 and b > 0 and a / b == F(5, 2)
        results.append((a, b))
    (a, b), (u, v) = results
    assert v == u * b / a
    # Changing gain only on the second target changes the answer; a stationary
    # emitter reports 1/C and independently corrects each gain if verified.
    changed = impact(F(5), F(3, 2), F(3, 7), F(3), F(13), F(9), F(1))
    assert a / changed == 5 and (a / root(F(4, 9))) / (changed / root(F(1, 9))) == F(
        5, 2
    )
    print(
        "Physical controls: first (A,B) increments",
        a,
        b,
        "second",
        u,
        v,
        "; inferred B/A=5/2; held B",
        v,
    )
    return results


def native():
    data = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    verify = run_path(str(HERE.parent / "read.py"))
    verify["main"]()
    _, relay_l, left, pilot, right, relay_r = data["ring"]
    cohorts = 0
    for rows, roster in zip(data["arms"], data["rosters"], strict=True):
        tables = {}
        for row in rows:
            if not row["science"]:
                continue
            payloads = tuple(row["bits"])
            raw = row["data"]["words"]
            spans = []
            for home, relay in ((left, relay_l), (right, relay_r)):
                marks = verify["listen"](
                    raw[str(home)], roster[str(home)][1], pilot, relay
                )
                spans.append(marks[1][0] - marks[0][0])
            tables.setdefault(payloads, {})[tuple(row["slow"])] = tuple(spans)
        for table in tables.values():
            assert table == {
                (0, 0): (3, 3),
                (1, 0): (7, 3),
                (0, 1): (3, 7),
                (1, 1): (7, 7),
            }
            a0, a1, b0, b1 = (F(*table[x]) for x in [(0, 0), (1, 0), (0, 1), (1, 1)])
            assert a0 == b1 == 1 and a1 * b0 == 1 and a1 == F(7, 3) > 1
            # If z=√a1, the artificial increments are z−1 and 1−1/z,
            # so their ratio is exactly z, not a floating-point coincidence.
            cohorts += 1
    assert cohorts == 6
    print(
        "Six native priority/mark cohorts: stationary-source substitution gives apparent squared B/A=7/3."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable checks.")
    ideal()
    native()
