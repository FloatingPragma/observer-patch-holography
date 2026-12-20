import json
from pathlib import Path

import numpy as np
from flint import ctx
from scipy.linalg import expm

from ...chime import ports
from ...unison_spindle import law as spindle
from .. import trace
from . import ambiguity as am


def test_root_and_archives():
    report = am.report()
    assert report == json.loads(Path(am.__file__).with_suffix(".json").read_bytes())
    c = report["certificate"]
    assert c["det"][1] < -0.0025
    assert c["contraction_upper"] < 0.000041
    assert c["correction_upper"] < 1e-11
    assert (
        c["shifted_phase_three"]["nominal"][1]
        < 0.445
        < c["shifted_phase_three"]["alternative"][0]
    )
    with np.load(am.acquire.DATA, allow_pickle=False) as f:
        i, t, h = am.packet.unpack(f, am.KEY)
    for j, band in enumerate(c["probabilities"]):
        q = trace.probabilities((i, t, np.zeros_like(h)), j, origin=3)[2, 5]
        assert band[0] - 1e-13 < q < band[1] + 1e-13


def test_projective_compensator():
    rho = spindle.RATIO
    A = ports.H[1] + ports.H[ports.OPPOSITE[1]] - (1 + rho) / 10 * ports.H.sum(0)
    g = spindle.G
    avg = g.trace() / 5
    np.testing.assert_allclose(A, g - avg * np.eye(5), atol=5e-15)
    delta = 0.713
    X = expm(1j * delta * A)
    np.testing.assert_allclose(np.linalg.det(X), 1, atol=5e-15)
    np.testing.assert_allclose(
        X @ expm(-1j * (delta + 0.1) * g),
        np.exp(-1j * avg * delta) * expm(-0.1j * g),
        atol=5e-15,
    )


def test_analytic_derivative():
    with ctx.workprec(160):
        inp, _ = am.delivered()
        ops = am.path(*inp)
        delta = am.arb("1e-9")
        for x in ([1] * 3, [am.arb(v) for v in am.CENTRE]):
            _, J, _ = am.evaluate(ops, x)
            for k in range(3):
                step = [v + delta * int(i == k) for i, v in enumerate(x)]
                back = [v - delta * int(i == k) for i, v in enumerate(x)]
                diff = (am.evaluate(ops, step)[0] - am.evaluate(ops, back)[0]) / (
                    2 * delta
                )
                assert abs(diff - am.acb(J[0, k], J[1, k])) < am.arb("1e-15")
