"""Terminal colours for the two orders, differentiating the actual probabilities."""

import json

import numpy as np

from . import folded_action as m
from .test_contact_clock import native
from .test_folded_action import determinant

STEPS = ((4, 0), (3, 1), (2, 0), (1, 1), (2, 1), (3, 0), (4, 1))
W = np.array([2, 1, 2, 3, 1, 2, 2])
EYE = np.eye(5)


def sweep(direction, t=0):
    """Chronological amplitude, first and second derivatives on colour-2 sites."""
    f, g, h = EYE, np.zeros_like(EYE), np.zeros_like(EYE)
    for (link, active), speed in zip(STEPS, direction, strict=True):
        d = EYE[link] - EYE[link - 1]
        odd = np.outer(d, d) / 2
        phase = -1j if active else 1
        if t:
            phase *= np.exp(-1j * t * speed)
        gate = EYE + (phase - 1) * odd
        dg = -1j * speed * phase * odd
        ddg = -(speed**2) * phase * odd
        h = gate @ h + 2 * dg @ g + ddg @ f
        g = gate @ g + dg @ f
        f = gate @ f
    return f, g, h


def readings(direction, t=0):
    f = sweep(W)[0]
    changed = sweep(direction, t)

    def probabilities(values):
        a, b, c = values
        r = (a.conj() * a).real
        dr = 2 * (a.conj() * b).real
        ddr = 2 * (a.conj() * c + b.conj() * b).real
        return np.stack((r, dr, ddr))

    return probabilities(x @ f for x in changed), probabilities(f @ x for x in changed)


def test_native_baseline_and_resolved_shift():
    saved = json.loads(m.OUT.read_bytes())
    assert saved["chart"]["holders"] == [291, 290, 481, 483, 480]
    assert list(zip(saved["links"], saved["active"], strict=True)) == list(STEPS)
    assert saved["slope_weights"] == W.tolist()
    a, b = native()
    marker = 3 ** np.arange(4, -1, -1)
    columns = (b @ a)[:, marker]
    assert abs(columns[marker] - a[0, 0] * b[0, 0] * sweep(W)[0]).max() < 1e-13
    assert abs(np.delete(columns, marker, axis=0)).max() < 1e-13
    for setting, expected in (
        (0, [[0.125, 0.125], [0.125, 0.125]]),
        (0.1, [[0.1193626981, 0.1110688341], [0.1187356725, 0.1089925379]]),
    ):
        reports = np.array(readings(W, setting))[:, 0, [3, 4], [2, 4]]
        assert abs(reports - expected).max() < 1e-10
        if setting:
            contrast = (reports[0] - reports[1]) @ [1, -1]
            assert -0.00145 < contrast < -0.001449 < -4 * 0.0003


def test_isolation_by_two_launches():
    # All values at zero are small dyadic rationals. No fitted differences.
    def drift(direction):
        later, earlier = readings(direction)
        return later - earlier

    rows = [(0, 2), (1, 2), (2, 2), (3, 2), (1, 4), (2, 4)]
    gradient = 64 * np.stack([drift(e)[1] for e in np.eye(7)], axis=-1)
    assert determinant(np.array([gradient[r][:6] for r in rows])) == 2**17
    assert np.array_equal(gradient @ W, np.zeros((5, 5)))
    assert gradient[3, 2].tolist() == gradient[4, 4].tolist() == [-8, 8, 0, 0, 0, 4, 0]
    curvature = 64 * drift(W)[2]
    assert curvature[3, 2] == 24 and curvature[4, 4] == 40
