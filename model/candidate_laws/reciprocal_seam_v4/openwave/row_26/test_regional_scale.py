"""Check the regional calibration independently in fixed-count coordinates."""

import json
from math import log, pi
import numpy as np
from . import regional_scale as a
from . import outside_history as h


def test_price_window():
    assert a.upper() > 0
    assert json.loads(a.OUT.read_text()) == json.loads(json.dumps(a.report()))
    weights = a.certificate()
    assert min(weights["edge"]) > 4e-8
    assert weights["ball"][-1] > 1 / 32
    with a.ctx.workprec(128):
        beta = a.arb.pi() ** 2 / 20
        assert (
            2 * a.arb(2).log() / 3
            < beta
            < a.arb(a.LOW)
            < a.arb(a.HIGH)
            < a.arb.pi() ** 2 / 8
        )
        p, _, _, d, alt, _ = map(float, a.target(beta))
    assert 0 < alt < p and 0 < p + d < p
    # Check both the coupled control and the change of the physical radius
    # required by the old reference.
    r = (3 - p) / 4
    k = 4 * float(beta) / log(2 * r / (1 - r))
    assert 1.28 < k < 1.35
    assert 0.936 < 20 * (2 * log(2) / 3) / pi**2 < 0.937
    assert abs(8 * pi**2 / 15 * pi / (8 * 4 * pi / 3) - float(beta)) < 1e-15
    _, rates = h.tables()
    do, dm, di, dq, dt = map(float, rates * h.arms()["total_fixed"])
    assert do == dt == 0 and dm < 0 < di
    assert abs(-float(beta) * dq + k * log(2 * r / (1 - r)) * (-dm / 4)) < 1e-17


def test_functional_and_conjugations():
    # Dense check using direct odd projections and an independent pinching.
    words = h.s.WORDS
    words = words[((words == 0).sum(1) == 2) & ((words == 1).sum(1) == 2)]
    ids = h.s.index(words)
    eye = np.eye(90)

    def odd(i, j):
        return 0.5 * (eye - eye[np.searchsorted(ids, h.s.perm(words, i, j))])

    def t(i):
        return eye - (1 + 1j) * odd(i, i + 1)

    left = t(1) @ t(3)
    sweep = t(0) @ t(2) @ t(4) @ left
    c = odd(1, 2) + odd(2, 3) + odd(1, 3)
    d = odd(2, 3) + 2 * t(2).conj().T @ odd(1, 2) @ t(2) - c
    ops = (odd(1, 2), odd(2, 3), odd(1, 3), d, c @ (2 * c - 3 * eye) / 9)
    op = (
        left.conj().T
        @ sum(v * q / a.UNIT for v, q in zip(a.DUAL, ops, strict=True))
        @ left
    )

    def check(h, scale, want):
        x, y = a.block(h)
        np.testing.assert_allclose(
            (x / scale).astype(float) + 1j * (y / scale).astype(float),
            want,
            rtol=0,
            atol=2e-12,
        )

    check(a.functional(), 24 * a.UNIT, op)
    lam, v = np.linalg.eigh((0.5 - 1j) * sweep + (0.5 + 1j) * sweep.conj().T)
    mask = np.abs(lam[:, None] - lam[None, :]) < 1e-8
    avg = v @ ((v.conj().T @ op @ v) * mask) @ v.conj().T
    check(*a.projected(), avg)
    # The -1 and -i eigenspaces both have multiplicity. Retain all coherences.
    for phase, dim in ((-1, 3), (-1j, 5)):
        assert 90 - np.linalg.matrix_rank(sweep - phase * eye) == dim
