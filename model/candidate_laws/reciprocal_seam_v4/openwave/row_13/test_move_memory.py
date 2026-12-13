"""Reconstruct movement and memory witnesses using only recorded probabilities."""

from math import isqrt
import json
from pathlib import Path

import numpy as np

from . import move_memory as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
ERR = m.UNIT // 50_000


def test_native():
    m.verify(m.read(), DATA)


def test_six_settings_and_classical_boundary():
    # If either guide is measured and rebuilt, the final effect pulled back
    # to the inputs is separable. For M tensor N, the classical margin is
    # tr(MN)/2. Check the operator identity before contraction.
    same = np.zeros((4, 4), complex)
    opposite = same.copy()
    for x in [
        np.eye(2),
        np.array([[1, 1], [1, -1]]) / np.sqrt(2),
        np.array([[1, 1], [1j, -1j]]) / np.sqrt(2),
    ]:
        for u, v in (x.T, x.T[::-1]):
            a, b = np.outer(u, u.conj()), np.outer(v, v.conj())
            same += np.kron(a, a) / 6
            opposite += np.kron(a, b) / 6
    swap = np.eye(4)[[0, 2, 1, 3]]
    assert np.linalg.norm(2 * same - opposite - swap / 2) < 1e-14
    # Erase both inputs' phases by copying their line into a private record.
    # A diagonal split of two different lines is the only way to pass odd.
    for mat, p in ((same, 1 / 3), (opposite, 2 / 3)):
        assert abs(mat[1, 1] + mat[2, 2] - p) < 1e-14


def floors(row):
    a, b, x, y = row["first"]
    p, q = row["odd"]
    assert p == 0
    d = (a - b) ** 2 + (2 * x - a - b) ** 2 + (2 * y - a - b) ** 2
    assert abs((a + b) ** 2 - d - 8 * m.UNIT * q) < 8 * m.UNIT
    lo = max(0, (a + b - isqrt(d) - 1) // 2 - ERR)
    hi = max(0, (a + b + isqrt(d)) // 2 - ERR)
    return lo, lo * hi


def test_witnesses():
    for name, filter_rate, low_rate, full, low in (
        ("N", 6700_000_000, 7_900_000, 44_000_000, 1_600),
        ("P", 12700_000_000, 109_000_000, 85_000_000, 26_000),
    ):
        assert [(v["start"], v["order"]) for v in DATA[name]] == [
            (c, k) for c in (4, 5) for k in range(3)
        ]
        for key, bound in (("full", full), ("low", low)):
            rates, det = zip(*(floors(row[key]) for row in DATA[name]), strict=True)
            assert sum(det) > 2 * bound * m.UNIT
            if key == "full":
                assert min(rates) > 0
                assert sum(rates) > filter_rate
            else:
                assert sum(rates) > low_rate


def test_low_odd_conditional_profile():
    # The ideal low antisymmetric port has marginal I/2 on each copy.
    from hashlib import sha256

    archive = Path(m.a.__file__).with_suffix(".json").read_bytes()
    assert sha256(archive).hexdigest() == DATA["source"]
    raw = Path(m.a.c.__file__).with_suffix(".json").read_bytes()
    assert (
        sha256(raw).hexdigest() == json.loads(archive)["sources"]["mobile_charge.json"]
    )
    reports = json.loads(raw)
    for name in "NP":
        for row in reports[name]:
            q = [sum(pair[:2]) / 2e9 for pair in row["shells"]]
            if name == "N":
                assert q[0] > 0.1051 and q[2] < -0.3301 and min(q[4:]) > 0.0001
            else:
                assert q[2] > 0.0691
