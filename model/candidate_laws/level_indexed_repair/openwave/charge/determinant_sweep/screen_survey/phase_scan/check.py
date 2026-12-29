"""Numerical instrument controls on the measured based paths. Angles in turns."""

import cmath
from fractions import Fraction as F
import gzip
from itertools import pairwise
import json
import math
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "based_read.py"))


def curves(level):
    """Return scalar-control curves and phases for the two distinct input lanes."""
    with gzip.open(HERE.parent / f"based{level}.json.gz", "rt") as handle:
        data = json.load(handle)
    survey = R["S"]["layout"]["Survey"](level, data["drain"])
    charts = {int(k): v for k, v in data["charts"].items()}
    pairs = survey.pairs()
    changed = [*pairs[4][0], pairs[5][0][0]]
    third = R["S"]["twist"](survey, changed)
    # A reciprocal shift of 1/48 at one link between two flat-hexagon
    # faces changes their curvatures. No sixth-root assumption for this arm.
    a, b = next(
        (a, b)
        for a, b in sorted(survey.sides)
        if a < b and not {a, b} & (survey.cap | survey.defects)
    )
    offgrid = (survey.sides[a, b][0], survey.sides[b, a][0])
    records = [(False, (F(0),) * 3)]
    split = [(False, (F(0), F(0)))]
    for (group, ring), panel in zip(survey.based(), data["rows"], strict=True):
        assert panel["added"] == group
        sides = {}
        if ring:
            for sense in (1, -1):
                run = panel["arms"][f"{sense}/original"]
                tapes = R["bilateral"](run, charts, 2 * len(survey.faces))
                arc = ring if sense == 1 else [ring[0], *ring[:0:-1]]
                for lane in (0, 1):
                    sides.update(R["first_lap"](tapes, charts, arc, lane, 1 << lane))
        edges = list(pairwise(ring + ring[:1]))
        nominal = sum(F(3 + 2 * (sides[u, v] - sides[v, u]), 6) for u, v in edges)
        alternate = nominal + sum(F(third[e], 6) for e in edges)
        offset = (int(offgrid in edges) - int(offgrid[::-1] in edges)) * F(1, 48)
        # Only one of the two physical copies of the directed link is
        # changed here: (u, lane 0) -> (v, lane 1), and its reciprocal.
        by_lane = [alternate, alternate]
        for i, edge in enumerate(edges):
            if edge == offgrid:
                by_lane[i % 2] += F(1, 48)
            elif edge == offgrid[::-1]:
                by_lane[1 - i % 2] -= F(1, 48)
        split.append((bool(len(ring) % 2), tuple(x % 1 for x in by_lane)))
        records.append(
            (
                bool(len(ring) % 2),
                tuple(x % 1 for x in (nominal, alternate, alternate + offset)),
            )
        )
    assert any(
        (48 * x[2]).denominator == 1 and (6 * x[2]).denominator != 1 for _, x in records
    )
    assert any(x != y for _, (x, y) in split)
    return records, split


def principal(t):
    return (t + F(1, 2)) % 1 - F(1, 2)


def normalize(c):
    return min(1, max(-1, c))


def read_winding(odd, real, composed, anchor):
    """Use only two real readings per setting and the surveyed return lane."""
    a = real[anchor]
    assert abs(a) < 1
    sine = math.sqrt(1 - a * a)
    doubled = []
    for is_odd, c, d in zip(odd, real, composed, strict=True):
        p = complex(c, (a * c - d) / sine)
        assert abs(p) > 0
        doubled.append(p if is_odd else p * p)
    # Beginning and end are the same calibrated reference. The caller must
    # supply a bound on the underlying increments including between marks.
    assert abs(doubled[0] - doubled[-1]) < 1e-12
    turns = sum(cmath.phase(q / p) for p, q in pairwise(doubled)) / math.tau
    assert abs(turns - round(turns)) < 1e-10
    degree = round(turns)
    assert degree % 2 == 0
    return abs(degree // 2)


def measure(odd, turns, tolerance):
    """Instrument simulation: the independent variables are NOT native fringes."""
    amp = [
        cmath.exp(1j * math.tau * float(t * (2 if o else 1)))
        for o, t in zip(odd, turns, strict=True)
    ]
    reference = next(i for i, p in enumerate(amp) if abs(p.real) <= 0.55)
    a = amp[reference]

    def perturbed(x, i, shift):
        if i in (0, len(amp) - 1):
            i = 0
        return normalize(x + (1 if (i + shift) % 2 else -1) * tolerance)

    real = [perturbed(p.real, i, 0) for i, p in enumerate(amp)]
    composed = [perturbed((a * p).real, i, 1) for i, p in enumerate(amp)]
    assert max(abs(a.real), abs(real[reference])) <= 0.6
    for p, c, d in zip(amp, real, composed, strict=True):
        # The separately observable next composite is a held prediction.
        assert (
            abs((a * a * p).real - (2 * real[reference] * d - c))
            < 4.2 * tolerance + 1e-12
        )
    return read_winding(odd, real, composed, reference)


def audit():
    for level in (1, 2):
        data, _ = curves(level)
        lanes = [o for o, _ in data]
        forecast = []
        for i in range(3):
            phi = [samples[i] for _, samples in data]
            advances = [principal(q - p) for p, q in pairwise(phi)]
            assert max(map(abs, advances)) <= F(3, 16)
            truth = sum(advances)
            assert truth == (2, 1, 1)[i]
            for error in (0, 0.02):
                assert measure(lanes, phi, error) == abs(truth)
            forecast.append(int(truth))
        print(level, "instrument controls, winding magnitudes", forecast)
    # Equal direct real readings even with fine sampling: reverse the
    # second half. One path completes a positive turn and the other unwinds.
    t = [F(j, 8) for j in range(9)]
    u = [min(x, 1 - x) for x in t]
    assert sum(principal(b - a) for a, b in pairwise(u)) == 0
    assert sum(principal(b - a) for a, b in pairwise(t)) == 1
    for j, (a, b) in enumerate(zip(t, u, strict=True)):
        repeat = 2 if j % 2 else 1
        assert (
            abs(
                math.cos(math.tau * float(repeat * a))
                - math.cos(math.tau * float(repeat * b))
            )
            < 1e-12
        )
    # At the boundary of the step condition, the full available *complex*
    # returns of an even/odd alternating scan can hide different windings.
    positive = [F(j, 4) for j in range(5)]
    folded = [F(0), F(1, 4), F(1, 2), F(1, 4), F(0)]
    for j, (a, b) in enumerate(zip(positive, folded, strict=True)):
        power = 2 if j % 2 else 1
        assert (power * (a - b)) % 1 == 0
    assert sum(b - a for a, b in pairwise(positive)) == 1
    assert sum(b - a for a, b in pairwise(folded)) == 0
    # Opposite lane phases preserve unit visibility while erasing every
    # odd double-pass phase. A second lap alone cannot qualify lane equality.
    for phi in (F(1, 6), F(1, 8)):
        assert (phi - phi) % 1 == 0 and (2 * phi) % 1 != 0
    assert 2 * (2 * math.pi * 3 / 16) + 4 * math.asin(4.5 * 0.02) < math.pi


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
