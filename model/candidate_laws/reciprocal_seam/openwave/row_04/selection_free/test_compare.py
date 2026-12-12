"""Recover both signs by number blocks, with independent c2 impulse evolution."""

import json
from itertools import product
from math import sqrt
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_04.selection_free import (
    compare as r,
)


def data():
    return json.loads((r.HERE / "result.json").read_bytes())


def solve():
    t, C, a, _, strict, _ = r.src.chart(1)
    idx = [t.seams.index(k) for k in sorted(strict)]
    E = np.zeros((8, 105))
    E[:, idx] = 3 * np.array(list(product([0, 1], repeat=3)))
    C = C.toarray()
    # A sharp write, one ordinary interval and removal of the same write.
    # Diagonalize on the seam side instead of using the field constructor.
    phi = -E @ C / 3
    E = (phi / a) @ C.T / 3
    k, V = np.linalg.eigh((C / a) @ C.T)
    V = V[:, k > 1e-8]
    k = k[k > 1e-8]
    nu = np.sqrt(k * (1 - k / 36))
    x = E @ V / np.sqrt(k)
    p = ((phi / a) @ C.T) @ V / np.sqrt(k)
    d = (nu * x + 1j * (p - k * x / 6)) / np.sqrt(36 * nu)
    return d, 1 - k / 18 - 1j * nu / 3


def test_local_reset():
    # Both local flags. No measurement of which nonblank, and no fitted
    # relative phase. The second copy uses the same sign convention.
    terms = r.src.repair_terms(6, 0)
    col = np.array([0.0, *[float(a.amplitude) for a in terms]])
    blank = np.eye(5)[0]
    reset = np.eye(5) - np.outer(col - blank, col - blank)
    bit = np.array([0, *[int(a.flux != 0) for a in terms]])
    held = np.array([col * (bit == i) * sqrt(2) for i in range(2)]).T
    first = reset @ held
    other = first.copy()
    other[0] = 0
    last = reset @ ((1 - 2 * bit)[:, None] * other)
    last[:, 1] *= -1
    np.testing.assert_allclose(first[0], last[0], atol=1e-15)
    np.testing.assert_allclose(last[1:], 0, atol=1e-15)
    np.testing.assert_allclose(abs(last[0]), 1 / sqrt(2), atol=1e-15)


def blocks(d):
    scale = np.exp(-np.sum(abs(d) ** 2, axis=1) / 2 + 1j * np.arange(8) ** 2) / sqrt(8)
    return [
        scale[:, None],
        scale[:, None] * d,
        scale[:, None] * (d[:, :, None] * d[:, None, :]).reshape(8, -1) / sqrt(2),
    ]


def test_number_swap():
    d, R = solve()
    x = blocks(d)
    out = data()
    assert (
        np.max(
            abs(np.sum(abs(x[1]) ** 2, axis=0) - np.array(out["one_lines"]) / r.PREC)
        )
        < 1e-13
    )
    for a in out["records"]:
        y = blocks(d * np.exp(1j * a["n"] * np.angle(R)))
        for phase, raw in zip([1, 1j], a["raw"], strict=True):
            # Swap contracts the two source tags too only in the joint score.
            z = [(x[i] @ y[i].conj().T) * phase ** (-i) for i in range(3)]
            joint = sum(z[i].trace() * z[2 - i].trace().conjugate() for i in range(3))
            field = sum(np.vdot(z[2 - i], z[i]) for i in range(3))
            packet = sum(
                np.linalg.norm(x[i]) ** 2 * np.linalg.norm(y[2 - i]) ** 2
                for i in range(3)
            )
            obs = np.asarray(raw) / r.PREC
            parity = obs * np.array([1, -1, 1])[:, None]
            assert abs(joint - (parity[:, 0] - parity[:, 1]).sum()) < 1e-12
            assert abs(field - parity.sum()) < 1e-12
            assert abs(packet - obs.sum()) < 1e-12
        assert abs(np.linalg.norm(y[1]) ** 2 - a["one"]) < 2e-13
        assert abs(abs(np.vdot(x[1], y[1])) ** 2 - a["joint"]) < 2e-13
    # A fixed input phase falsely counts 0+2 interference on the actual
    # source too. This estimate exceeds even the purity ceiling p^2.
    single = np.array(out["records"][0]["raw"][0]) / r.PREC
    false = (single[:, 0] - single[:, 1]) @ np.array([1, -1, 1])
    assert false > 2 * out["one"] ** 2


def test_general_stable_recurrence_and_missing_step():
    # Fresh real canonical coordinates and a range of scales, with a
    # deliberately singular chart direction excluded by taking positive k.
    rng = np.random.default_rng(510)
    k = np.linspace(0.2, 8.9, 9)
    x, p = rng.normal(size=(2, 9))
    for h, action in product([0.001, 0.3, 0.65], [0.1, 18, 1e4]):
        nu = np.sqrt(k * (1 - h**2 * k / 4))

        def amplitude(q, v):
            return (nu * q + 1j * (v - h * k * q / 2)) / np.sqrt(2 * action * nu)

        b = amplitude(x, p)
        after = p - h * k * x
        rotated = amplitude(x + h * after, after)
        np.testing.assert_allclose(
            rotated, (1 - h**2 * k / 2 - 1j * h * nu) * b, atol=1e-13
        )
        assert not np.isclose(
            np.linalg.norm(b), np.linalg.norm(amplitude(x, after)), rtol=1e-8
        )


def test_every_phase_and_mark():
    d, R = solve()
    truth = data()
    for a in truth["records"]:
        phase = np.exp(0.7185j)
        actual = r.observe([r.output(d, R, a["n"], phase * q) for q in (1, 1j)])
        np.testing.assert_allclose(actual, [a["joint"], a["field"]], atol=1e-12, rtol=0)
    assert truth["marked"]["joint"] < truth["marked"]["field"]
    assert abs(truth["marked"]["field"] - truth["records"][0]["field"]) < 1e-12
    assert truth == r.run()
