"""Check whether any two normal-mode frequencies reproduce the measured gain."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import acos, factorial, isqrt, lcm
import sys

import numpy as np
import sympy as sp

from .. import read as loop
from . import read

OUT = read.HERE / "lines.json"


def nonsquare(x):
    return (
        isqrt(x.numerator) ** 2 != x.numerator
        or isqrt(x.denominator) ** 2 != x.denominator
    )


def phase_map(t):
    """Rational bracket for 18(1−cos t), on [0,2]."""
    assert 0 <= t <= 2
    first = sum(
        18 * (-1) ** (j + 1) * t ** (2 * j) / factorial(2 * j) for j in range(1, 11)
    )
    return first, first + 18 * t**22 / factorial(22)


def isolate():
    g, r, e = loop.charts.archive(2)
    c = loop.charts.sphere_chart("observer 0", "registered", g, r, e)
    count = len(c.curl)
    gram = sp.Matrix(
        count,
        count,
        lambda i, j: sum(v * c.curl[j].get(k, 0) for k, v in c.curl[i].items()),
    )
    scale = lcm(*(a.numerator for a in c.areas))
    matrix = gram * sp.diag(*(int(scale / a) for a in c.areas))
    coeff = list(map(int, matrix.charpoly().all_coeffs()))
    assert coeff[-1] == 0 and coeff[-2] != 0

    def value(x):
        u, v = x.numerator * scale, x.denominator
        total, power = 1, 1
        for t in coeff[1:-1]:
            power *= v
            total = total * u + t * power
        return total

    # Floating point only proposes intervals. Count and sign checks prove coverage.
    a = np.sqrt(np.asarray(c.areas, dtype=float))
    spectrum = np.linalg.eigvalsh(np.asarray(gram, dtype=float) / a / a[:, None])[1:]
    prev = 0
    intervals = []
    for z in spectrum:
        j = round(float(z) * 10**10)
        lo, hi = Q(j - 1, 10**10), Q(j + 1, 10**10)
        assert prev < lo < hi < 9 and value(lo) * value(hi) < 0
        prev = hi
        k = round(acos(1 - float(z) / 18) * 10**8)
        left, right = Q(k - 1, 10**8), Q(k + 1, 10**8)
        assert phase_map(left)[1] < lo and hi < phase_map(right)[0]
        intervals.append(((left, right), (lo, hi), (lo * (36 - lo), hi * (36 - hi))))
    assert len(intervals) == count - 1 == 93
    return intervals


def separated(lo, hi, q2, margin=Q(0)):
    return (lo > margin and (lo - margin) ** 2 > q2) or (hi + margin) ** 2 < q2


def run():
    data = read.run()
    manifest = loop.RUNS / "manifest.json"
    assert sha256(manifest.read_bytes()).hexdigest() == data["small_manifest"]
    archive = read.load(read.OLD / "record.json", read.SMALL)["archive"]
    assert (
        sha256(
            (loop.RUNS / f"level2-seed{loop.charts.SEED}.npz").read_bytes()
        ).hexdigest()
        == archive
    )
    intervals = isolate()
    comparisons = []
    for sample, ppm in zip(data["level2"], [29, 19, 1], strict=True):
        q = sample["q_squared"]
        assert nonsquare(q)
        for a in intervals:
            for b in intervals:
                assert separated(a[0][0] / b[0][1], a[0][1] / b[0][0], q, Q(ppm, 10**6))
                for j in [1, 2]:
                    assert a[j][0] > q * b[j][1] or a[j][1] < q * b[j][0]
        comparisons.append(
            dict(face=sample["face"], squared_gain=q, phase_abs_gap_over_millionths=ppm)
        )
    W = 10 * 4**202
    targets = []
    for sample in data["level202"]:
        local = sample["observed_squared"]
        full = 1 - sample["measured_weight"] / W
        assert nonsquare(local) and nonsquare(full)
        targets.append(
            dict(
                face=sample["face"],
                rim_squared=local,
                full_chart_squared=full,
                denominator_twos=405,
            )
        )
        assert full.denominator % 2**405 == 0 and full.denominator % 2**406 != 0
    return dict(
        release=data["release"],
        manifests=data["manifests"],
        manifest2=data["small_manifest"],
        archive2=archive,
        positive_lines=len(intervals),
        pairs=len(intervals) ** 2,
        level2=comparisons,
        level202=targets,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    text = json.dumps(run(), default=str, indent=2) + "\n"
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(text)
    else:
        assert text == OUT.read_text()
