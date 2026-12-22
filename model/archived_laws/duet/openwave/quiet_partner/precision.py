"""Two nearly identical early calibrations separated by one matched orientation."""

import json
from math import pi, sqrt, cos, sin
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet.receipts import same
from . import forecast, mixed, sample, turns

OUT = Path(__file__).with_suffix(".json")
Z = np.array([0.0, 0.0, 1.0])
P, Q = (sqrt((1 + s / sqrt(5)) / 2) for s in (1, -1))
A = np.array([0, P, -Q])
B = np.array([P, Q, 0])
ALT = np.array([2728.0, -975.0, 0.0]) / 2897.0
S, C = sin(pi / 6), cos(pi / 6)
READ = np.array([[(1 - C) / sqrt(5), t * S * Q, C + (1 - C) * P**2] for t in (-1, 1)])


def rotation(d):
    h = forecast.hazards()
    scale = h["quiet"] * (1 - C)
    eye = np.eye(3)
    assert abs(d @ d - 1) < 1e-12 and d @ Z == 0
    x = scale * (2 * eye - np.outer(A, A) - np.outer(d, d))
    w, v = np.linalg.eigh(x)
    assert np.all((READ @ v) * (Z @ v) > 0)
    before = np.linalg.solve(eye + x / h["before"], Z)
    gap = np.linalg.inv(eye + x / h["question"])

    def prob(n):
        return (1 + READ @ np.linalg.matrix_power(gap, n) @ before) / 2

    return prob


def signed(d, rows):
    h = forecast.hazards()
    base = READ @ Z
    odd = READ @ np.cross(Z, d)

    # With the sign of the first pulse retained, average every later sign.
    def moment(z, n):
        loss = h["quiet"] * (1 - z)
        return (
            h["before"]
            / (h["before"] + loss)
            * (h["question"] / (h["question"] + loss)) ** n
        )

    expected = variance = 0.0
    observed = size = 0
    for source, _, n, exit_kind, t, tag, eps, count in rows:
        if source != 10 or n >= 40 or exit_kind != "strict" or t != 1 or eps != 1:
            continue
        k = (moment(C, n) - moment(0, n)) / (1 - moment(0, n))
        p = (1 + (base[t] + odd[t] * S / C) * k) / 2
        assert 0 < p < 1
        expected += count * p
        variance += count * p * (1 - p)
        size += count
        observed += count * (tag == 4)
    return dict(
        one_positive=((1 + base * C + odd * S) / 2).tolist(),
        n=size,
        hits=observed,
        expected=float(expected),
        deviation=float(sqrt(variance)),
        residual=float((observed - expected) / sqrt(variance)),
    )


def collect(data):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    sim = mixed.native()
    p, q = rotation(B), rotation(ALT)
    for n in mixed.TEST:
        np.testing.assert_allclose(p(n), (1 + sim(1, 1, n)) / 2, rtol=0, atol=1e-12)
    early = [float(q(n)[0] - p(n)[0]) for n in (1, 2)]
    late = [float(q(n)[1] - p(n)[1]) for n in (9, 61)]
    assert max(map(abs, early)) < 1.11e-7
    # KL(q||p) is at most the chi-squared divergence, per independent pair.
    bound = sum(d * d / (p(n)[0] * (1 - p(n)[0])) for n, d in enumerate(early, 1))
    current, other = [signed(d, data["signed"]) for d in (B, ALT)]
    calibration = json.loads(turns.OUT.read_text())["turns"]["tag4"][1]
    np.testing.assert_allclose(current["one_positive"], calibration, rtol=0, atol=1e-12)
    # Static scalar relaxations with an age-independent common mixing law.
    # For x = rho**20, 1 - x(4x-3)^2 lies between zero and one on [0,1].
    contrasts = {str(n): sim(1, 1, n).tolist() for n in (1, 21, 41, 61)}
    witness = contrasts["1"][0] + sum(
        factor * (contrasts[n][0] - contrasts[n][1])
        for n, factor in (("21", -9), ("41", 24), ("61", -16))
    )
    assert witness > 1.006
    return dict(
        contrasts=contrasts,
        scalar_bound_test=witness,
        early_difference=early,
        later_difference=late,
        alternative_overlap_sq=float((A @ ALT) ** 2),
        equal_prior_success_bound=float(0.5 + 0.5 * sqrt(65536 * bound / 2)),
        native=current,
        comparison=other,
    )


def verify(data=None):
    if data is None:
        data = json.loads(sample.OUT.read_text())
    result = collect(data)
    assert same(result, json.loads(OUT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = collect(json.loads(sample.OUT.read_text()))
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        result = verify()
    print(result)
