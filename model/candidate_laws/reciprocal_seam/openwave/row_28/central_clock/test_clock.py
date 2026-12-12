"""Independent nonlinear recovery and angle controls for a central interval."""

from fractions import Fraction as Q
from itertools import product
import json
from math import cosh, acos, degrees

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_28.central_clock import read


def test_replay_and_boxes():
    r = read.run()
    assert json.loads(json.dumps(r, default=str)) == json.loads(read.OUT.read_bytes())
    d = read.load(read.DISK, read.DISK_SHA)["384"]["data"]
    for row in r["probes"][:2]:
        inputs = [
            d[str(a)]["readings"][f"disk/{row['width']}/{i}"]
            for a in row["cuts"]
            for i in (3, 4)
        ]
        raw = [v[j] for v in inputs for j in ("slope", "later")]
        answers = []
        for eps in product((-read.ERR, read.ERR), repeat=len(raw)):
            values = [a + e for a, e in zip(raw, eps, strict=True)]
            answers.append(read.infer(zip(values[::2], values[1::2], strict=True)))
        assert list(row["interval"]) == [min(answers), max(answers)]


def test_positive_and_held():
    # H T=log 2. The second pulse is at the midpoint, the first has
    # equal displaced components at offsets ±T. Arbitrary detector gains.
    def c(t):
        return (Q(2) ** t + Q(2) ** (-t)) / 2

    for cuts in ((4, 5), (5, 9)):
        rows = []
        for L in cuts:
            for offset in (1, 0):
                gain = Q(L + offset, 3 + L * offset)
                slopes = [
                    gain * (c(L) - (c(j - offset) + c(j + offset)) / 2)
                    for j in range(3)
                ]
                first, next_step, held = slopes
                assert (first - held) / (first - next_step) == Q(9, 2)
                rows.append((first, next_step))
        assert read.infer(rows) == Q(1, 4)


def test_flat_and_singularity():
    pairs = [(Q(r * r - m), Q(r * r - m - 1)) for r in (4, 5) for m in (2, 1)]
    assert read.infer(pairs) == 0
    with pytest.raises(AssertionError):
        read.infer([pairs[0], pairs[0], pairs[2], pairs[2]])


def test_angles():
    # Independent hyperbolic cosine law at sides 1.
    h = 0.125
    c = cosh(1)
    assert abs(read.angle(h, 1 / h) - degrees(acos((c * c - c) / (c * c - 1)))) < 1e-12
    assert abs(read.angle(0, 8) - 60) < 1e-12
