"""Independent interval extraction, line controls and rational local forecasts."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import lcm
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).parent
DATA = json.loads((HERE / "readings.json").read_bytes())
S = DATA["scale"]


def phases(values):
    z = np.array(values) / S
    z = z[..., 0] + 1j * z[..., 1]
    assert abs(z).min() > 0.61
    return z, np.angle((z[..., 1] * z[..., 0].conj()).prod(axis=-1)) / 2


def test_all_records():
    assert (
        sha256((HERE.parent / "listen.json").read_bytes()).hexdigest()
        == DATA["source_sha256"]
    )
    assert len(DATA["cases"]) == 16
    counts = [0, 0]
    for case in DATA["cases"]:
        assert case["at_y"]["work"] == (17 if case["mask"][0] else 27 / 16)
        assert len(case["words"]) == (7 if case["mask"][0] else 49)
        for reader in ["x", "reference"]:
            for f in case[reader]["flashes"]:
                z, p = phases(f["quadratures"])
                assert z.shape[:2] == (len(case["words"]), len(case[reader]["routes"]))
                np.testing.assert_allclose(
                    p, np.array(f["phase"]) / S, rtol=0, atol=5.1e-13
                )
                e = np.array(f["meter"]) / S
                assert np.min(abs(e).max(axis=1)) > 0.003
                moving = e != 0
                counts[0] += p.size
                counts[1] += int((~moving).sum())
                assert abs(p + e / 54).max() < 2e-12
                gain = -54 * p[moving] / e[moving]
                assert np.max(abs(gain - 1)) < 1.3e-8
                # Turn the final phase on one meter only. No reweighting.
                shift = 0.1 * p
                z[..., 1] *= np.exp(1j * shift[..., None])
                changed = np.angle((z[..., 1] * z[..., 0].conj()).prod(axis=-1)) / 2
                altered = -54 * changed[moving] / e[moving]
                assert np.max(abs(altered - 1.1)) < 1.5e-8
    assert counts == [5852, 8]


def test_no_fixed_gain_for_raw_phase():
    c = DATA["cases"][0]
    assert c["home"] == 59 and c["mask"] == [0, 0, 0]
    i = c["words"].index([4, 4])
    a, b = [np.array(f["phase"][i]) / S for f in c["x"]["flashes"]]
    # Same paths and stocks for two different marked intervals.
    assert abs(abs(a[0] * b[1]) - abs(a[1] * b[0])) > 6e-5
    assert a[1] * b[1] < 0 and a[0] * b[0] > 0


@pytest.mark.collider
def test_rational_forecast():
    """No oscillator calculation. Apply the integer c2 polynomial to each meter."""
    from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.rotating_rim.return_area.hands import (
        measure as m,
    )

    build, _, _ = m.collider()
    for case in DATA["cases"]:
        home = case["home"]
        mask = case["mask"]
        w, peers = m.release({59: 1, 22: 2}[home], home)
        if case["full"]:
            w["enrolled"][:] = True
        outer = m.neighbourhood(w, home, peers)
        for i, j in enumerate(w["peers"][home]):
            w["enrolled"][home, i] = w["enrolled"][j, w["back"][home, i]] = not mask[
                peers.index(j)
            ]
        ch = build(w, observer=home)
        edge, index, _, words, raw = m.supports(ch, home, peers, outer, mask)
        assert list(map(list, words)) == case["words"]
        initial = raw.copy()
        for (u, v), step in [(edge, 3), ((0, 16), -1)]:
            initial[:, index[min(u, v), max(u, v)]] += step / 2 if u < v else -step / 2
        assert np.all(initial * 8 == np.rint(initial * 8))
        corners = np.rint(6 * ch.area()).astype(int)
        common = lcm(*map(int, corners))
        den = 9 * common
        # Unbounded Python integers. Some cleared numerators exceed 64 bits.
        c = ch.C.toarray().astype(int).astype(object)
        for reader, q in [("x", 3), ("reference", -1)]:
            lines = case[reader]["routes"]
            m0 = np.zeros((ch.S, len(lines)), dtype=object)
            for j, path in enumerate(lines):
                for u, v in zip(path[:-1], path[1:], strict=True):
                    m0[index[min(u, v), max(u, v)], j] = q if u < v else -q
            for f in case[reader]["flashes"]:
                n = f["event"][0][0]
                prev, cur = m0, m0
                for i in range(n):
                    t = c @ ((6 * common // corners)[:, None] * (c.T @ cur))
                    nxt = 2 * den * cur - t - den * (den if i else 1) * prev
                    prev, cur = cur, nxt
                num = (initial * 8).astype(int) @ cur
                observed = np.array(f["meter"])
                np.testing.assert_allclose(
                    (num / (8 * den**n)).astype(float),
                    observed / S,
                    rtol=0,
                    atol=5.1e-13,
                )
                np.testing.assert_array_equal(num == 0, observed == 0)
                if (num == 0).any():
                    i = words.index((5, 5))
                    assert Q(int(num[i, 1]), 8 * den**n) == -Q(1, 6)
