"""Independent real recurrence and signed comparisons."""

from collections import Counter
import cmath
from copy import deepcopy
from fractions import Fraction as Q
import json
from math import exp, sqrt

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_04.confined_birth.measure import (
    HERE,
    aperture,
    cases,
    measure,
)


def test_receipt():
    r = measure()
    assert r == json.loads((HERE / "records.json").read_bytes())
    a = r["records"]
    assert r["written"] == 14 and r["rim_controls"] == 14
    assert Counter((x["N"], x["H"]) for x in a) == {(2, "1/14"): 24, (6, "3/56"): 2}
    assert Counter(len(x["controls"]) for x in a) == {0: 13, 1: 12, 2: 1}
    assert min(abs(Q(r["change"])) for x in a for r in x["controls"]) == Q(1, 75)
    assert sum(x["blind_min_0_256"] < 0.054 for x in a) == 13


def test_rim():
    for row, p, t, writes in cases():
        main, frames = aperture(row, p, t, writes[t])

        def read(f):
            return [Q(int(a), int(f[1])) for a in f[2]]

        fields = list(map(read, frames))
        for i, e in enumerate(row[8]):
            g = (e[7] * Q(main["X"], main["N"])) ** 2
            for x, y, z in zip(fields, fields[1:], fields[2:]):
                a, b = y[i] - x[i], z[i] - y[i]
                assert 81 * (a * a + b * b) - 99 * a * b == g
                assert max(abs(a), abs(b)) > Q(1, 11)
    h = deepcopy(p)
    h["corners"][2] += 6
    # Disturb one cancellation while retaining the pair.
    h["right"][next(i for i, x in enumerate(h["right"]) if x == 2)] = 3
    with pytest.raises(AssertionError):
        aperture(row, h, t, writes[t])


def test_charge_reports():
    for v in json.loads((HERE / "records.json").read_bytes())["records"]:
        X, N = v["X"], v["N"]
        omega = sqrt(7 * 29 / 36)
        labels = v["X_other"]
        for i, b in enumerate(labels):
            x, y, phase = float(X), 0, 0
            for n in range(257):
                # Symmetric momentum in the real coordinates, after the
                # terminal displacement. Sum the one-step phases directly.
                if str(n) in v["contrasts"]:
                    a, c = v["contrasts"][str(n)][i]
                    norm = ((omega * (x - X) / 7) ** 2 + (y - (x - X) / 6) ** 2) / (
                        36 * N * omega
                    )
                    observed = cmath.rect(exp(-norm / 2) / len(labels), phase)
                    assert abs(complex(a, c) / v["unit"] - observed) < 8e-11
                phase -= (9 + (X + 2 * b) * (x - X) / (7 * N)) / 108
                y -= x / 3
                x += 7 * y / 3
