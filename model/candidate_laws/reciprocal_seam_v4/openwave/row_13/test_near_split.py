"""A paired mean test including failures and a meter sensitive to the split mark."""

import json
from pathlib import Path

import numpy as np

from . import fragment_meter as f
from .reader import probes

RECEIPT = json.loads(Path(f.__file__).with_suffix(".json").read_bytes())


def test_near_split_means():
    raw = json.loads(Path(f.e.__file__).with_suffix(".json").read_bytes())
    row = next(r for r in raw["release"] if r["count"] == 20)
    x = probes()[13]
    np.testing.assert_allclose(x, np.array([1, 0, 0, 0, 1j, 0]) / np.sqrt(2))
    m = f.e.decode(row["fragment_block"]) @ x
    p = np.vdot(m, m).real
    u, left, i, _ = f.half(True)
    v, right, j, _ = f.half(False)
    floor = np.ix_(i, j)
    y = np.zeros((120, 120), complex)
    y[floor] = m.reshape(4, 4) / np.sqrt(p)
    separated = (f.WORDS[:, 5, None] == 0) | (f.WORDS[None, :, 0] == 0)
    assert not np.any((left @ y + y @ right.T)[~separated])
    back = u.conj().T @ y @ v.conj()
    a = 0.1

    def price(q):
        return np.vdot(q, left @ q + q @ right.T).real

    for connected in (False, True):
        bridge = f.bridge().reshape(y.shape) if connected else 1
        forward = bridge * (u @ y @ v.T)
        # Only this arm has support outside the two independent halves.
        t = (forward + back) / 2
        lost = (1 - np.linalg.norm(forward) ** 2) / 4
        norm = 1 + a**2 * (np.linalg.norm(t) ** 2 + lost)
        probes_in_halves = [(y + z * a * t) / np.sqrt(norm) for z in (1j, -1j)]
        for q in probes_in_halves:
            assert abs(np.linalg.norm(q) ** 2 + a**2 * lost / norm - 1) < 1e-12
        contrast = price(probes_in_halves[0]) - price(probes_in_halves[1])
        key = "rates" if connected else "disconnected"
        split, b, c, d, e = np.array(RECEIPT[key])[:, 13] / f.UNIT
        assert abs(split - p) < 1e-13
        predicted = 2 * a * 10 * (b - c - d + e) / (p * norm)
        assert abs(contrast - predicted) < 2e-9
        if not connected:
            assert abs(contrast) < 1e-12
            continue
        assert 0.0192334 < contrast < 0.0192336
        assert 0.00033211 < p * norm / (1 + a) ** 2 < 0.00033212
        for q in probes_in_halves:
            assert 0.99514 < np.linalg.norm(q[floor]) ** 2 < 0.99515
        kept = [z * separated for z in probes_in_halves]
        s = np.linalg.norm(kept[0]) ** 2
        assert abs(s - np.linalg.norm(kept[1]) ** 2) < 1e-12
        assert abs(price(kept[0]) - price(kept[1]) - contrast) < 1e-12
        assert 0.00033149 < s * p * norm / (1 + a) ** 2 < 0.00033150
        # A conserved countercontrol d I + c Im U can fit both separated
        # means on this input, at the price of a nonzero marking response.
        h, k = [q / np.sqrt(s) for q in kept]

        def phase(q):
            return np.vdot(q, bridge * (u @ q @ v.T)).imag

        c = (price(h) - price(k)) / (phase(h) - phase(k))
        d = price(h) - c * phase(h)
        assert 0.77321 < c < 0.77322 and 10.15757 < d < 10.15758
        assert abs(price(k) - c * phase(k) - d) < 1e-12
        # The unmarked J contrast vanishes. On the marked copies the
        # complements agree. Independently evaluate the surviving difference.
        turn = (
            np.linalg.norm(separated * back) ** 2
            - np.linalg.norm(separated * forward) ** 2
        )
        assert abs(a * c * turn / norm - contrast) < 1e-12
