import json
from itertools import product

import numpy as np
from scipy.linalg import expm

from . import transit_limits as t


def test_receipt():
    assert t.receipt() == json.loads((t.HERE / "transit_limits.json").read_bytes())


def test_direct_detections():
    s, w, _, launch = t.strand_motion.apparatus()
    orders = [launch] + [np.all(w == [2, i, 9 - i, 3, 1], axis=1) for i in (4, 5)]
    v = np.array(orders, dtype=complex).T
    gates = [expm(-1j * s._generator(g)) for g in s.layers]
    data = t.arrivals()
    for n in range(9):
        for col, arm in enumerate(("free", "marked", "reverse")):
            labels = [2, 5, 4, 3, 1] if col == 2 else [2, 4, 5, 3, 1]
            for name, (visit, p) in data[arm].items():
                i, j = map(t.LETTERS.index, name)
                value = np.sum(abs(v[w[:, j] == labels[i], col]) ** 2)
                if n < visit:
                    assert value < 1e-25
                if n == visit:
                    assert abs(value - p) < 6e-13
        v = gates[n % 3] @ v


def test_single_bit_predicts_remote_span():
    for path, sign in [(t.opening.read(), 1), (t.control(), -1)]:
        reading = t.pilot(path)
        a, b = t.aligned.A, t.aligned.B
        assert np.sign(reading["end_score"] + b * b) == sign
        expected = np.hypot(a + b, 3 * b) if sign > 0 else 4 * b
        assert abs(reading["span"] - expected) < 6e-13


def test_timing_discriminator():
    records = t.arrivals()
    r = t.calibration(records)
    assert -0.604 < r["contrast"] < -0.603
    # A hypothetical separated response would recover the middle length.
    for x, y, z, u, v, a, d in product((1, 2), repeat=7):
        ba = x + u + a
        bd = y + z + u + d
        ca = x + y + v + a
        cd = z + v + d
        assert (bd + ca - ba - cd) / 2 == y
