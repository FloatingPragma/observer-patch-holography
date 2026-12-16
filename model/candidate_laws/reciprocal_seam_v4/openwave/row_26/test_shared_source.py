"""Two disjoint observer methods for the steady prediction table."""

from itertools import product
import json
from math import log

import numpy as np

from . import shared_source as ss
from .probe_guide import registration, gates, advance, open_guide, effect
from . import probe_rank


def test_entropy_control_and_forecast():
    d = ss.receipt()
    saved = json.loads(ss.OUT.read_text())
    assert d["results"] == saved["results"]
    base = d["arms"]["uniform"]
    for label, t in [("even", 1), ("odd", -1), ("half", 0.5)]:
        arm = d["arms"][label]
        assert abs(arm["Q"] - base["Q"]) < 1e-13
        assert abs(arm["purity"] - (1 + t * t) / 20) < 1e-13
        for site, p in arm["records"].items():
            assert np.array_equal(p[:-1], base["records"][site][:-1])
            assert abs(p[-1] - (0.5 + t / 5)) < 1e-13
    assert abs(base["entropy"] - d["arms"]["even"]["entropy"] - log(2)) < 1e-13
    for key, arm in d["arms"].items():
        for site, p in arm["records"].items():
            assert (
                np.max(abs(np.subtract(p, saved["arms"][key]["records"][site]))) < 1e-13
            )


def test_same_spectrum_control():
    from ..row_23.neutral_balance import basis
    from .crossing_bit import crossing

    for key in ("F", "R"):
        a, b = ss.isospectral(ss.launch_directions()[key] / 2048)
        np.testing.assert_allclose(
            np.linalg.eigvalsh(a), np.linalg.eigvalsh(b), rtol=0, atol=1e-13
        )
        for u in (ss.ID, ss.B):
            delta = u @ (b - a) @ u.conj().T
            assert all(abs(np.vdot(t, delta)) < 1e-13 for t in basis([0, 1, 4, 5]))
            for i in (1, 3):
                x, y, _, p = crossing(i)
                assert abs(np.vdot(p + (x + y) / 6, delta) - 1 / 6144) < 1e-13


def test_joint_sign_parities_and_strict_marginals():
    # Resolve each sign separately, then combine. Any missing factor is blind.
    cases = []
    for signs in product((1, -1), repeat=3):
        e = ss.ID
        for sign, i in zip(signs, (0, 2, 4), strict=True):
            e = e @ (ss.ID + sign * ss.swap(i)) / 2
        e = ss.pull(ss.B, e)
        assert np.vdot(ss.R, e) == np.prod(signs)
        if np.prod(signs) == 1:
            cases.append(e)
    assert np.array_equal(sum(cases), ss.YES)
    for j in range(6):
        assert all(w[j] != z[j] for w, z in zip(ss.WORDS, ss.WORDS[::-1], strict=True))


def test_visitor_fifth_instead_of_sign():
    intervals = json.loads(probe_rank.OUT.read_text())["guides"]
    cases = ss.experiments()
    for k, sheet in registration().items():
        for row in intervals[k]:
            j = row["site"]
            s, _, x, pos = open_guide(sheet, [j], [1])
            for step in gates(s) * 5:
                x = advance(step, x)
            home = effect(x, pos[:, -1] == 1)
            width = np.vdot(home, ss.R).real
            assert abs(width - row["fifth_complement"]) < 1e-13 and width > 0.011
            for arm in cases.values():
                p = arm["records"][str(j)]
                exact = ss.recover(j, p)
                # Invert with a provisional sign rate 1/2. Solve the missing component.
                y = ss.recover(j, [*p[:-1], 0.5])
                y += ss.R * np.vdot(home, exact - y) / width
                assert np.linalg.norm(y - exact) < 1e-9
