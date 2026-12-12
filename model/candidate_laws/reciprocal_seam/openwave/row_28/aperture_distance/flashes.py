"""One simultaneous electric word, two listeners and a test independent of gains."""

import argparse
from fractions import Fraction as F
from itertools import product
import json
from math import atan2, degrees, isqrt, sqrt
from pathlib import Path
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_28.light_area.collective import (
    pilot,
)
from model.candidate_laws.reciprocal_seam.openwave.row_28.sky_angles import (
    measure as sky,
)

SEND = (116, 133, 135, 139)
LISTEN = (2, 18)
ERROR = F(1, 40000000)
RAY = F(35, 1000)


def bounds(x):
    scale = 10**40
    j = isqrt(x.numerator * scale**2 // x.denominator)
    return F(j, scale), F(j + 1, scale)


def moment(row):
    return tuple(
        sum(a * x for a, x in zip(v, row, strict=True)) for v in (sky.CX, sky.CY)
    )


def dot(a, b):
    return a[0] * b[0] + 3 * a[1] * b[1]


def sine(u, v):
    d = dot(u, v)
    lo, hi = bounds(dot(u, u) * dot(v, v))
    assert lo > 0
    lower, upper = sorted((d / lo, d / hi))
    return bounds(max(F(0), (1 - upper) / 2))[0], bounds(min(F(1), (1 - lower) / 2))[1]


def ratio(m):
    # Positions 0,1,2,3. Every label enters the numerator and denominator once.
    radii = [sine(m[i], m[j]) for i, j in [(0, 1), (2, 3), (0, 2), (1, 3)]]

    def interval(delta):
        (a, b), (c, d), (e, f), (g, h) = [(x - delta, y + delta) for x, y in radii]
        assert min(a, c, e, g) > 0
        return a * c / (f * h), b * d / (e * g)

    return interval(F(0)), interval(RAY)


def code(rows, word):
    return tuple(
        sum(c * z for c, z in zip(row, word, strict=True))
        for row in zip(*rows, strict=True)
    )


def receiver(panel):
    z = [moment(row) for row in panel]
    norm2 = min(dot(u, u) for u in z)
    # At most 2 epsilon per side in a sum of six vectors.
    # A displacement with that norm rotates the vector at most arcsin(noise/norm).
    assert (12 * ERROR) ** 2 < norm2 * (1 - (1 - RAY**2 / 2) ** 2)
    words = list(product((-1, 0, 1), repeat=4))
    lookup = {code(panel, u): u for u in words}
    assert len(lookup) == 81
    gap = min(
        max(map(abs, code(panel, u))) for u in product(range(-2, 3), repeat=4) if any(u)
    )
    assert gap > 2 * ERROR
    null = sp.Matrix(panel).T.nullspace()
    assert len(null) == 1
    nominal, envelope = ratio(z)
    return dict(
        first_changes=[list(map(str, v)) for v in panel],
        word_count=len(lookup),
        minimum_separation=str(gap),
        null=[str(t) for t in null[0]],
        shortest_squared_moment=str(norm2),
        angles=[round(degrees(atan2(sqrt(3) * float(v), float(u))), 7) for u, v in z],
        ratio=list(map(str, nominal)),
        with_direction_error=list(map(str, envelope)),
        approx=[float(a) for a in envelope],
    )


def record(root=None):
    source, cols, n, depth, *_ = pilot.geometry(root)
    rings = {i: sky.rim(cols[i], n[i]) for i in SEND + LISTEN}
    assert all(len(v) == 6 for v in rings.values())
    assert len({u for e in rings.values() for k in e for u in k}) == 36
    assert max(depth) == 12 and max(depth[i] for i in rings) == 5
    assert pilot.HOME in {u for k in rings[2] for u in k}
    sides = pilot.signs(cols)

    def observe(word):
        initial = {
            k: F(v * sign)
            for j, sign in zip(SEND, word, strict=True)
            for k, v in cols[j].items()
            if sign
        }

        def panel(x):
            return {
                i: tuple(-cols[i][e] * x.get(e, F(0)) for e in rings[i]) for i in LISTEN
            }

        current = initial
        for nxt in pilot.direct(cols, n, initial, 4):
            assert not any(any(row) for row in panel(current).values())
            assert all(len(sides[e]) == 2 for e, val in current.items() if val)
            current = nxt
        return panel(current)

    raw = [observe([int(k == j) for j in SEND]) for k in SEND]
    rows = {i: [r[i] for r in raw] for i in LISTEN}
    assert sp.Matrix(rows[2]).row_join(sp.Matrix(rows[18])).rank() == 4
    results = {i: receiver(rows[i]) for i in LISTEN}
    # Undo the final inverse-area multiplier on each exposed mouth.
    for i in LISTEN:
        weights = []
        for e in rings[i]:
            (other,) = (j for j in sides[e] if j != i)
            weights.append(F(n[other], 6))
        scaled = [
            moment([x * w for x, w in zip(row, weights, strict=True)])
            for row in rows[i]
        ]
        nominal, envelope = ratio(scaled)
        results[i]["weights"] = list(map(str, weights))
        results[i]["corrected"] = list(map(str, nominal))
        results[i]["corrected_approx"] = float(nominal[0])
    assert F(results[2]["corrected"][0]) > F(results[18]["corrected"][1])
    assert F(results[2]["with_direction_error"][0]) > F(
        results[18]["with_direction_error"][1]
    )
    trials = []
    for word in [(1, -1, 1, 0), (-1, 1, -1, 0), (1, 1, -1, -1), (0, 0, 0, 0)]:
        outputs = observe(word)
        decoded = {}
        for i in LISTEN:
            answers = [
                v
                for v in product((-1, 0, 1), repeat=4)
                if code(rows[i], v) == outputs[i]
            ]
            assert answers == [word]
            decoded[i] = list(answers[0])
        trials.append(
            dict(
                sent=list(word),
                read=[list(map(str, outputs[i])) for i in LISTEN],
                decoded=decoded,
            )
        )
    return dict(
        release=source["release"],
        manifests=source["manifests_sha256"],
        ports_sha256=source["ports_sha256"],
        send=SEND,
        receive=LISTEN,
        rims=rings,
        step=4,
        side_error=str(ERROR),
        direction_error=str(RAY),
        estimates=results,
        examples=trials,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    print(json.dumps(record(parser.parse_args().mounted), indent=2))
