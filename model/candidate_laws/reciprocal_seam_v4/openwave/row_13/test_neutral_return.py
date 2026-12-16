"""Native charged contact checks, receipt tolerances and the blind short window."""

import json
from math import hypot, pi, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector, CHARGE_THIRDS
from . import neutral_return as nr, neutral_window


def low(a):
    u, v, x, y = a
    z = (u + v) / 2
    return z - hypot(u - z, x - z, y - z)


def test_two_line_results():
    data = json.loads(nr.OUT.read_bytes())
    old = json.loads(neutral_window.OUT.read_bytes())
    now = nr.report()
    for key in (
        "manifest",
        "holders_443_to_449",
        "links_443_to_448",
        "certificate",
        "unit",
    ):
        assert data[key] == now[key]
    assert data["manifest"] == old["manifest"]
    assert data["links_443_to_448"] == "ABCDBA"
    assert data["unit"] == 10**12
    eps = 4e-8 + 2e-5 + 1e-10
    for side, free, hit, excess in (
        ("N", 0.00349, 0.00091, 0.00165),
        ("P", 0.0088, 0.0022, 0.0012),
    ):
        for key, v in data[side].items():
            np.testing.assert_allclose(v, now[side][key], rtol=0, atol=50)
        for key, other in (("gap9", "direct9"), ("gap16_free", "direct16")):
            np.testing.assert_allclose(
                data[side][key], old[side][other], rtol=0, atol=50
            )
        d = {k: np.array(v) / data["unit"] for k, v in data[side].items()}
        back = d["compact16_hit"]
        assert low(back) > hit + eps
        assert low(d["compact16_free"]) > free + eps
        delta = back + d["compact16_miss"] - d["compact16_free"]
        assert low(delta) > excess + 3 * eps
        assert low(d["gap16_free"] - 1.6 * d["gap10"]) > 2.6 * eps
        assert low(d["gap10"] - (0.5 * d["gap9"])) > 1.5 * eps
        for z in (
            4 * back - d["gap10"],
            3 * back - d["gap16_hit"],
            d["compact16_miss"] - d["gap16_miss"],
            delta - d["gap16_free"] + d["gap16_hit"] + d["gap16_miss"],
        ):
            assert max(abs(z)) < 4e-12


def test_native_reentry_with_arbitrary_spectator():
    # One labelled spectator, unknown coherent position. Retain all columns,
    # including identical U. No measurement at 16 on the C17 trials.
    _, slots, _ = nr.neutral_decoder.chart()
    sites = range(440, 450)
    for entry in (0, -3):
        for other in (1, 4, 5):
            labels = dict.fromkeys(sites, 0)
            labels.update({444: 4, 446: other})
            edges = [(i, i + 1) for i in sites[:-1]]
            s = Sector(
                edges,
                labels,
                [entry + int(i >= 446) * CHARGE_THIRDS[other] for i, _ in edges],
            )
            w = np.array(s.words)
            z = np.eye(len(w))[:, (w[:, 4] == 4) & ((w[:, 6:] != 0).sum(1) == 1)]

            def gram(mask):
                return z[mask].conj().T @ z[mask]

            for t in range(10, 18):
                active = [
                    k for k, (i, _) in enumerate(edges) if slots[i] == (t - 1) % 7
                ]
                z = expm(-1j * s._generator(active)) @ z
                if t == 10:
                    early = gram((w[:, 4] == 4) & (w[:, 5] == 0))
                if t == 16:
                    returned = (w[:, 5] == 4) & ((w[:, :5] != 0).sum(1) == 0)
                    back = gram(returned)
                    adjacent = gram(returned & (w[:, 6] != 0))
            inside = gram((w[:, :6] != 0).sum(1) == 0)
            assert np.linalg.eigvalsh(back)[0] >= 0.125 - 1e-13
            np.testing.assert_allclose(4 * back, early, atol=1e-13, rtol=0)
            np.testing.assert_allclose(adjacent + 2 * inside, back, atol=1e-13, rtol=0)


def test_three_sweeps_are_needed():
    # Short core with one occupant and exactly two holes. Restrict survivors
    # at each admission, then allow the two interior contacts in D,B order.
    t = float(nr.TAU)
    r = 1 - t**2
    m = np.array([[1, 0, 0], [r / t, 1 / t, 0], [r / t**2, 2 * r / t**2, 1 / t**2]])
    assert t * t / np.linalg.norm(m, 2) ** 2 > float(nr.LOSS)
    for e in (0, -3):
        for letter in (1, 4, 5):
            q = CHARGE_THIRDS[letter]
            g = pi / 4
            assert g * np.sinc(hypot(g, (q * q + 2 * e * q) / 216) / pi) > t
            sec = Sector(
                [(j, j + 1) for j in range(3)], {0: 0, 1: 0, 2: 0, 3: letter}, [e] * 3
            )
            ok = np.array([w[0] == 0 for w in sec.words])
            for cut in (True, False):
                step = np.eye(4)
                for k in (0, 1, 2):
                    step = (
                        expm(-1j * sec._generator([] if cut and k == 0 else [k])) @ step
                    )
                kept = step[np.ix_(ok, ok)]
                assert abs(np.linalg.norm(kept @ kept, 2) - 1) < 1e-13
                peak = np.linalg.norm(kept @ kept @ kept, 2) ** 2
                if cut:
                    assert abs(peak - 1) < 1e-13
                else:
                    assert peak < 1 - float(nr.LOSS)
    assert (1 - sqrt(1 - float(nr.LOSS))) / (
        4 * (1 + sqrt(1 - float(nr.LOSS)))
    ) > 0.0028
