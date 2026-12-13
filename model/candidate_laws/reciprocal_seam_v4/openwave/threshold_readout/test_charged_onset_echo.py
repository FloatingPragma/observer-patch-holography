"""Check the charge line selection, external prices and forward comparison."""

from collections import Counter
from itertools import pairwise
import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import charged_onset_echo as e

DOC = json.loads(Path(e.__file__).with_suffix(".json").read_bytes())
SRC = json.loads(Path(e.m.__file__).with_suffix(".json").read_bytes())
BASE = SRC["guides"]["6"]


def test_replay_and_resolution():
    check(e.read(), DOC)
    freq, inverse, held = e.decoder()
    assert len(freq) == 23 and min(np.diff(freq)) > 0.12
    design = np.exp(-1j * np.outer(np.arange(1, 33), freq))
    np.testing.assert_allclose(inverse @ design, np.eye(23), atol=1e-13, rtol=0)
    np.testing.assert_allclose(held @ design, np.exp(-47j * freq), atol=1e-13, rtol=0)
    assert np.linalg.norm(inverse, np.inf) < 1.50 and sum(abs(held)) < 5.39
    eps = 2 * np.sqrt(2) * 1e-4
    assert 3 * eps < 0.00085 and 2 * 6.39 * eps < 0.00362
    assert 2 * np.arcsin(eps / 0.998) / 30 < 0.000019
    for key, row in DOC["panels"].items():
        direct = row["simultaneous"]
        x, y = e.overlaps(direct["ports"])
        assert min(abs(x), abs(y)) > 0.998
        assert abs(direct["coefficient"] - 1 / 108) < 1e-13
        assert abs(row["predicted_modulus"] - row["measured_modulus"]) < 1e-12
        lo = np.array(row["coefficient_moduli"])[12:]
        if key == "endpoint":
            assert lo[0] > 0.0204
        else:
            assert lo[:3].max() < 1e-12 and lo[3] > 0.011
            a, b = abs(e.overlaps(row["ports"][0]))
            assert b - a - 2 * eps > 0.0185


def unitary():
    cal = BASE["calibration"]
    r = cal["gap"]
    g = np.arctan2(np.sin(r / 2), np.cos(r / 2) - 1 + BASE["neutral"][0])
    chi = g * (0.5 - cal["odd"]) / (4 * cal["transfer"])
    u = np.eye(6, dtype=complex)
    for group in ((2,), (1, 3), (0, 4)):
        for k in group:
            u[[k, k + 1]] = np.exp(-1j * g) * (
                np.cos(g) * u[[k, k + 1]] + 1j * np.sin(g) * u[[k + 1, k]]
            )
    return u, chi


def test_reflection_and_absolute_price():
    u, chi = unitary()
    eye = np.eye(6)
    for sign, ids in ((1, [0, 2, 4]), (-1, [1, 3, 5])):
        r = (eye[:, :3] + sign * eye[::-1, :3]) / np.sqrt(2)
        phases = np.sort(-np.angle(np.linalg.eigvals(r.T @ u @ r)))
        np.testing.assert_allclose(phases, e.lines()[ids], rtol=0, atol=1e-12)
    for key, row in DOC["panels"].items():
        wave = np.array(row["profile"])
        path = BASE["panels"]["broad"]["closures"]
        current = Counter()
        for j, sites in path:
            for a, b in pairwise(sites):
                current[tuple(sorted((a, b)))] += wave[j - 1] * (1 if a < b else -1)
        cost = sum(p * p for p in current.values())
        assert cost == row["simultaneous"]["external_norm2"]
        assert cost == dict(broad=11, fine=87, endpoint=4)[key]
        offset = sum(
            p * current[tuple(sorted((a, b)))] * (1 if a < b else -1)
            for a, b, p in SRC["chart"]["exterior"]
        )

        def pulse(t):
            linear = 2 * offset - 4 * sum(wave) + 8 * np.r_[0, wave.cumsum()]
            return np.exp(-1j * chi * (t * linear + t * t * (cost + wave @ wave)))

        # No inverse visit, overlap equals the predicted mean of one diagonal.
        z = e.overlaps(row["simultaneous"]["ports"])
        np.testing.assert_allclose(
            z, [np.vdot(pulse(k), pulse(k + 1)) / 6 for k in (0, 1)], atol=1e-11, rtol=0
        )
        d = pulse(9)
        if key != "endpoint":
            np.testing.assert_allclose(d, d[::-1], atol=1e-12, rtol=0)
        else:
            assert abs(d[0] - d[-1]) > 0.6
        for n, pair in zip(DOC["delays"], row["ports"], strict=True):
            f = np.linalg.matrix_power(u, n)
            moment = f.conj().T @ np.diag(d) @ f
            delayed = d.conj()[:, None] * moment * d
            # Marking every initial lower site makes the two inputs agree.
            np.testing.assert_allclose(
                moment.diagonal(), delayed.diagonal(), atol=1e-12, rtol=0
            )
            assert abs(np.trace(moment)) > 5
            np.testing.assert_allclose(
                e.overlaps(pair),
                [moment.sum() / 6, delayed.sum() / 6],
                atol=1e-11,
                rtol=0,
            )
