"""A finite angular comparison and separately booked hand tests."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
import json
from math import ceil, floor, pi, sqrt
from pathlib import Path

import numpy as np
from ..sky_angles import measure as sky

HERE = Path(__file__).resolve().parent
hand = sky.ring.hand
SEED = 28121207
GAP = 8
DUTY = (5 - sqrt(5)) * pi / 12


def dot_cross(r, s):
    a, b = r["moment"]
    x, y = s["moment"]
    return a * x + 3 * b * y, abs(a * y - b * x)


def angle(r, s):
    u, v = dot_cross(r, s)
    return F(u * u, u * u + 3 * v * v)


def ratio(trials, total):
    left, right = [hand.elapsed(panel, total) for panel in trials]
    lo, hi = hand.divide_positive(right, left)
    return [floor(1e6 * lo), ceil(1e6 * hi)]


def compare():
    cols, corners, scale, digest, rims, first = sky.detector()
    readings = {(i, j): first(i, j, 0) for i, j in permutations(rims, 2)}
    tally = Counter()
    survivors = []
    for triangle in combinations(rims, 3):
        tally["triples"] += 1
        if not all(readings[i, j] for i, j in permutations(triangle, 2)):
            continue
        tally["mutual"] += 1
        for a in triangle:
            o, b = [j for j in triangle if j != a]
            u, v = dot_cross(readings[a, o], readings[a, b])
            if u or not v:
                continue
            tally["right_corners"] += 1
            h, j = dot_cross(readings[b, a], readings[b, o])
            k, cross_o = dot_cross(readings[o, a], readings[o, b])
            if min(h, j, k, cross_o) <= 0:
                continue
            tally["two_acute"] += 1
            if h * k == 3 * j * cross_o:
                tally["flat"] += 1
            if h * k <= 3 * j * cross_o:
                continue
            tally["deficit"] += 1
            t = angle(readings[o, a], readings[o, b])
            w = angle(readings[b, a], readings[b, o])
            # The end-to-end lapse is symmetric in the two acute angles.
            q2 = (1 - t) * (1 - w) / (t * w)
            assert q2 == F(3 * j * cross_o, h * k) ** 2
            survivors.append(
                dict(
                    centre=o,
                    turn=a,
                    outer=b,
                    ratio_area=str(t),
                    other_area_ratio=str(w),
                    lapse=str(F(3 * j * cross_o, h * k)),
                    members_of_observer_zero_face=[
                        i
                        for i in (o, a, b)
                        if sky.ring.survey.START in set().union(*rims[i])
                    ],
                )
            )
    traces = {}
    pairs = set()
    for s in survivors:
        o, a, b = [s[k] for k in ("centre", "turn", "outer")]
        pairs.add((o, b))
        for i, j in permutations([o, a, b], 2):
            record = readings[i, j]
            assert record["t"] == readings[j, i]["t"]
            traces[f"{i} sees {j}"] = record
    # Separate delayed-launch comparisons on matched copies. A pulse and a
    # reference delayed identically on both arms preserve the stationary path.
    rng = np.random.default_rng(SEED)
    total = (len(pairs) + 1) * 2 * hand.CHECKPOINTS * 2

    def gap(factor):
        return hand.hand_counts(
            0, GAP, DUTY * factor, rng.uniform(-pi, pi), hand.CHECKPOINTS, rng
        )

    clocks = {}
    for o, b in sorted(pairs):
        # Independent fresh preparations. Choose one local enrolled side per clock.
        panels = [gap(1), gap(1)]
        clocks[f"{o} to {b}"] = dict(
            ports=[rims[o][0], rims[b][0]], panels=panels, ppm=ratio(panels, total)
        )
    control = [gap(1), gap(6 / 7)]
    reference = json.loads((sky.HERE / "readings.json").read_text())
    assert digest == reference["engine_sha256"]
    return dict(
        release=reference["release"],
        manifests=reference["manifests"],
        engine_sha256=digest,
        survey_sha256=reference["survey_sha256"],
        scale=scale,
        tally=dict(tally),
        survivors=survivors,
        traces=traces,
        seed=SEED,
        shots=hand.SHOTS,
        quadratures=total,
        gap=GAP,
        clocks=clocks,
        control=dict(panels=control, ppm=ratio(control, total)),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions for replay")
    print(json.dumps(compare(), indent=2))
