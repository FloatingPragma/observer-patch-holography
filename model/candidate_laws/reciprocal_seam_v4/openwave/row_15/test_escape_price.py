"""Check the conditional action, tensor inequalities and adversarial preparations."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from . import escape_price as a

SAVED = json.loads(Path(a.__file__).with_suffix(".json").read_bytes())
UNIT = 10**12
SCALE = 4 * UNIT


def test_replay():
    a.verify(a.read(), SAVED)
    assert SAVED["budget"] == 27 and SAVED["unit"] == UNIT
    for script in (a.e, a.intact):
        receipt = json.loads(Path(script.__file__).with_suffix(".json").read_bytes())
        for key in ("manifest", "holders", "layers", "priorities"):
            assert receipt[key] == SAVED[key]
        for t in ("12", "20"):
            bank = SAVED["trials"][t]
            if script is a.e:
                target = next(
                    r["trillionths"] for r in receipt["release"] if str(r["count"]) == t
                )
                got = bank["split"]["free"]
            else:
                target = receipt["series"][t]["banks"]["floor"]
                got = bank["compact"]["free"]
            assert max(abs(np.subtract(target, got))) <= 1


def form(y):
    """Twice the frequency matrix in trillionths."""
    assert len(y) == 36 and all(0 <= x <= UNIT and type(x) is int for x in y)
    m = sp.diag(*[2 * x for x in y[:6]])
    for k, (i, j) in enumerate(combinations(range(6), 2)):
        b = y[i] + y[j]
        m[i, j] = 2 * y[6 + 2 * k] - b + sp.I * (b - 2 * y[7 + 2 * k])
        m[j, i] = sp.conjugate(m[i, j])
    return m


def calibrated(t, doc=SAVED):
    ans = []
    for label in ("split", "compact"):
        r = doc["trials"][str(t)][label]
        g, h = form(r["free"]), form(r["probed"])
        ans.extend((2 * g, 27 * (g + 2 * h - 2 * UNIT * sp.eye(6))))
    return ans


def positive(m):
    assert m == m.H
    for j in range(1, m.rows + 1):
        assert m[:j, :j].det(method="domain-ge") > 0


def tensor_bound(full, i, j, gap):
    """Classical mixture cross terms, including the two equal-class cases."""

    def cross(x, y):
        return sp.kronecker_product(x[i, i], y[j, j])

    g, b, h, c = full
    mixed = cross(b, h) + cross(h, b) - cross(g, c) - cross(c, g)
    positive(1000 * mixed - gap * (cross(g, h) + cross(h, g)))


def test_matched_classes_and_unread_mixtures():
    full = calibrated(20)
    n, p = slice(3), slice(3, 6)
    for sl, gap in [(n, 79), (p, 866)]:
        g, b, h, c = [x[sl, sl] for x in full]
        for x, y, minimum in [(g, b, 50), (h, c, 3)]:
            positive(x - minimum * (SCALE // 10**6) * sp.eye(3))
            positive(y)
            positive(15 * x - y)
        tensor_bound(full, sl, sl, gap)
    tensor_bound(full, n, p, 459)


def test_coherence_and_age_controls():
    def difference(t, rho, floor):
        g, b, h, c = [sp.expand(sp.trace(rho * x)) for x in calibrated(t)]
        assert min(g, h) > floor * (SCALE // 10**6)
        assert 0 < b < 15 * g and 0 < c < 15 * h
        return (b / g - c / h) * 1000

    x = sp.Matrix([1, 0, 0, 0, 0, -sp.I])
    assert -178 < difference(20, x * x.H / 2, 5) < -177
    assert 568 < difference(20, sp.diag(1, 0, 0, 0, 0, 1) / 2, 5) < 569
    assert -82 < difference(12, sp.diag(1, 0, 0, 0, 0, 0), 2) < -81


def test_exposure_by_differencing_the_two_site_rotations():
    """Directly vary every duration on the cross-class control, for a numerical check."""
    wdata, spaces, ids = a.e.m.sector(12)
    w, stride, codes, cuts = wdata
    start, q, _, split = a.e.setup(wdata, spaces, ids)
    compact = (q == 12) & (cuts[:, 5] == 0) & (w[:, 5] == 1) & (w[:, 6] == 1)
    swaps, det = a.e.projection()
    even = a.intact.signal()
    z = np.array([1, 0, 0, 0, 0, -1j]) / np.sqrt(2)
    dt = 1e-6
    v = np.repeat((start @ z)[:, :, None], 2, axis=2)
    g = np.pi / 4
    duration = np.array([1 - dt, 1 + dt])
    phase = np.exp(-1j * q[:, None, None] * duration / 108)
    turns = [(np.eye(5) + s) / 2 for s in swaps]
    angles = np.exp(-2j * g * duration)
    gates = {}
    for k in range(11):
        new = codes + (w[:, k + 1] - w[:, k]) * (stride[k] - stride[k + 1])
        rows = np.flatnonzero(w[:, k] != w[:, k + 1])
        other = np.searchsorted(codes, new[rows])
        h = ((cuts[other, k] ** 2 - cuts[rows, k] ** 2) / 216)[:, None, None]
        r = np.hypot(g, h)
        phase0 = np.exp(-1j * (g + h) * duration)
        f = 1j * np.sin(r * duration) / r
        cc = (w[:, k] == 1) & (w[:, k + 1] == 1)
        rank = (w[:, :k] == 1).sum(1)
        gates[k] = (
            rows,
            other,
            phase0 * (np.cos(r * duration) + f * h),
            np.exp(-1j * (g - h) * duration) * f * g,
            [np.flatnonzero(cc & (rank == i)) for i in range(5)],
        )
    for layer in SAVED["layers"] * 5:
        v *= phase
        for k in layer:
            rows, other, stay, hop, cc = gates[k]
            v[rows] = stay * v[rows] + hop * v[other]
            for group, p in zip(cc, turns, strict=True):
                y = p @ v[group]
                v[group] = y + angles * (v[group] - y)
    _, b, _, c = calibrated(20)
    for block, expected in [(det @ v[split], b), (even @ v[compact], c)]:
        # -Im <x(1-dt)|x(1+dt)>/(2dt) approximates Re <x|i∂x>.
        observed = -np.vdot(block[:, 0], block[:, 1]).imag / (2 * dt * 5)
        target = np.vdot(z, np.asarray(expected, complex) @ z).real / SCALE
        assert abs(observed - target) < 1e-10


def test_probe_scores_and_terminal_null():
    # A last visit on the two accepted colour sectors is exactly the floor.
    swaps, _ = a.e.projection()
    t = a.intact.signal()
    np.testing.assert_allclose(swaps[2] @ t, t, rtol=0, atol=1e-14)
    assert SAVED["layers"][-1] == [5]
    # Read an earlier sign in a noncommuting example on the same colour space.
    x = t + 0.3 * (swaps[1] @ t)
    x /= np.linalg.norm(x)
    odd = (x - swaps[1] @ x) / 2
    yes = abs(t @ odd) ** 2
    no = abs(t @ (x - odd)) ** 2
    free = abs(t @ x) ** 2
    assert yes > 0.001 and no > 0.001
    assert abs(yes + no - free) > 0.001
    assert abs((yes - no + free) / 2 - (x @ t) * (t @ odd)) < 1e-14
