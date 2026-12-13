from fractions import Fraction as Q
from itertools import product
import json

import numpy as np
import pytest

from . import read


def test_record():
    assert json.loads(json.dumps(read.audit())) == json.loads(
        (read.HERE / "record.json").read_bytes()
    )


def test_forward_all_openings():
    _, _, c = read.setup()
    schedule = read.weights(c)
    kicks = json.loads(read.ray.MODES.read_bytes())["sharp"]["strict_seams"]
    for bits in product((0, 1), repeat=6):
        # Independent forward replay with nonzero electric and magnetic backgrounds.
        e = np.arange(193, dtype=np.int64) - 60
        b = np.arange(27, dtype=np.int64) ** 2
        answer = Q(0)
        for t, q in zip(read.STEPS, schedule, strict=True):
            gain = 9 ** (t + 3)
            if t == 0:
                e[read.SOURCES] += gain * np.array(
                    [x * entry["nonzero"] for x, entry in zip(bits, kicks, strict=True)]
                )
            answer += Q(int(q @ (c.T @ e)), gain)
            b = 9 * b - 3 * c.T @ e
            e = 9 * e + c @ (b // 3)
        assert answer == -54 * bits[2]


def test_sensitive_to_missing_turn():
    _, _, c = read.setup()
    schedule = read.weights(c)
    schedule[2, 6] -= 1
    with pytest.raises(AssertionError):
        read.verify(c, schedule)


def test_ground_by_quadrature():
    # Integrate the two actual interference arms before tracing out E.
    data = json.loads((read.HERE / "record.json").read_bytes())
    points, weights = np.polynomial.hermite.hermgauss(24)
    for obs, f in zip(data["passive"], (-1 / 27, 1 / 243), strict=True):
        for key, mu in [("blank", 0.0), ("live", f)]:
            field = mu + np.sqrt(2 * obs["variance"]) * points
            a, b = [np.exp(-1j * (field + s) ** 2 / 108) for s in (2, -2)]
            prediction = [
                np.dot(weights, np.abs(a - theta * b) ** 2) / (12 * np.sqrt(np.pi))
                for theta in (1, 1j)
            ]
            np.testing.assert_allclose(obs[key], prediction, atol=1e-14, rtol=0)
    # A storage mark at j destroys the recombination irrespective of source.
    u = read.tr.ball.exchange(np.pi / 4)[1:3, 1:3]
    s = u.conj().T @ np.diag([1, -1]) @ u
    for phase in (0, 4):
        phi = np.diag(np.exp(1j * np.array([phase, -phase])))
        v = phi @ s[:, 0]
        marked = np.diag(np.abs(v) ** 2)
        assert abs((s @ marked @ s.conj().T)[1, 1] / 3 - 1 / 6) < 1e-14
