"""Independent contractions and checks of the finite alias bound."""

import json
from pathlib import Path
import numpy as np

from . import split as s


def test_certificate():
    assert s.read() == json.loads(Path(s.__file__).with_suffix(".json").read_bytes())
    assert s.BOUND > 0.10738 + 0.001 and 0.10636975 < 0.10738 - 0.001


def test_product_constraints():
    g = s.run
    a, b, w, d = s.contractions()
    mu, nu = s.phases()
    old = g.alias.families()
    window = g.Window(1022, 1045, 2)
    waves = window.launch(old.values())
    one_per = np.array(
        [i for i, r in enumerate(window.words) if tuple(x // 8 for x in r) == (0, 1, 2)]
    )
    assert len(one_per) == s.N
    for col, sg in [(2, -1), (3, 1)]:
        wave = waves[window.window[one_per], col]
        np.testing.assert_allclose(np.linalg.norm(wave), 1, rtol=0, atol=1e-13)
        for x, y, z in [(b, a, mu), (w, d, nu)]:
            assert np.linalg.norm((s.tri(x) - sg * z * s.tri(y)) @ wave) < 1e-9


def test_dual_assembly():
    a, b, w, d = s.contractions()
    mu, nu = s.phases()
    # Direct norm test against an arbitrary split into positive and negative glides.
    rng = np.random.default_rng(813)
    v = rng.normal(size=1024) + 1j * rng.normal(size=1024)
    v /= np.linalg.norm(v)
    plus, minus = np.split(v, 2)
    h = (np.eye(8)[::2] + np.eye(8)[1::2]) / np.sqrt(2)
    val = (1 - s.BOUND) * np.linalg.norm(plus + minus) ** 2 - np.linalg.norm(
        s.tri(h) @ (plus + minus)
    ) ** 2
    for x, y, z in [(b, a, mu), (w, d, nu)]:
        for sg, u in [(1, plus), (-1, minus)]:
            lft = s.tri(x) @ u
            rhs = s.tri(y) @ u
            val += s.FAC * (
                np.vdot(lft, lft).real
                + np.vdot(rhs, rhs).real
                - 2 * sg * (z * np.vdot(lft, rhs)).real
            )
    assert abs(val - s.SLACK - np.vdot(v, s.matrix() @ v)) < 1e-9
