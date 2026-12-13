"""Tables, full coverage and direct matcher checks on all 24 fragment blocks."""

from itertools import product
import json
from pathlib import Path

import numpy as np

from . import positive_split as p

RECORD = json.loads(Path(p.__file__).with_suffix(".json").read_bytes())
ERR = 1.0e-4


def test_bounds():
    p.verify(p.read(), RECORD)
    rows = RECORD["divisions"]
    assert len(rows) == 12
    assert {tuple(r["left_LUV"]) for r in rows} == set(
        product(range(2), range(3), range(2))
    )
    for r in rows:
        assert r["cut"] == 3 + sum(r["left_LUV"])
        assert r["left"]["last"] == -3 * r["left_LUV"][0]
        assert r["right"]["last"] == 0
        for a in (r["left"], r["right"]):
            if a["size"] == 1:
                assert a["chord"] is None and all(
                    z == a["stationary"] for z in a["sweep"]
                )
            else:
                assert a["chord"] > 68000

    def scores(key):
        return (
            np.asarray(
                [np.asarray(r["left"][key]) + np.asarray(r["right"][key]) for r in rows]
            )
            / p.UNIT
        )

    for price, goal in zip(
        [*scores("sweep").T, scores("stationary")],
        [3.302, 3.504, 3.423, 3.313, 4.145],
        strict=True,
    ):
        assert min(price) - 2 * ERR > goal
        assert {
            tuple(r["left_LUV"])
            for i, r in enumerate(rows)
            if price[i] <= min(price) + 4 * ERR
        } == {(0, 1, 1), (0, 2, 0)}


def test_electric_and_odd_visits():
    # Check the full dynamics against native two-site gates on a nontrivial
    # coherent probe of each fragment, including both neutral order sectors.
    rng = np.random.default_rng(753)
    for r in RECORD["divisions"]:
        a, b, c = r["left_LUV"]
        for start, spec in ((0, (a, b, c)), (r["cut"], (1 - a, 2 - b, 1 - c))):
            w, cut, d, u = p.part(start, *spec)
            stride = 6 ** np.arange(w.shape[1] - 1, -1, -1)
            data = (w, stride, w @ stride, cut)
            q = np.asarray(p.m.Q)[w]
            assert np.all(
                np.diff(cut, axis=1, prepend=-3 if start == 0 else -3 * a) == q
            )
            n = len(w)
            v = rng.normal(size=n) + 1j * rng.normal(size=n)
            v /= np.linalg.norm(v)
            v0 = v.copy()
            prices = []
            for i, layer in enumerate((p.s.LAYERS * 2)[:7]):
                active = [k - start for k in layer if 0 <= k - start < w.shape[1] - 1]
                price = abs(v) ** 2 @ ((cut**2).sum(1) / 108)
                for edge in active:
                    perm = w.copy()
                    perm[:, [edge, edge + 1]] = w[:, [edge + 1, edge]]
                    y = v[np.searchsorted(data[2], perm @ stride)]
                    y[(w[:, edge] == 1) & (w[:, edge + 1] == 1)] *= -1
                    price += np.pi / 8 * np.linalg.norm(v - y) ** 2
                prices.append(price)
                v *= np.exp(-1j * (cut**2).sum(1) / 108)
                for edge in active:
                    p.m.gate(edge, data, [np.array([[-1j]])] * 2)(v[:, None, None])
                if i == 3:
                    assert np.linalg.norm(u @ v0 - v) < 1e-11
            for i, h in enumerate(d):
                assert abs(np.vdot(v0, h @ v0) - sum(prices[i : i + 4])) < 1e-11


def test_same_neutral_symmetry():
    # The winning 5|5 left uses two neutral slots. Its all-upper minimum
    # embeds in the even order when one becomes a vacancy.
    w, _, d, u = p.part(0, 0, 2, 0)
    ordered, _, a, b = p.part(0, 0, 1, 1)
    ids = {tuple(y): i for i, y in enumerate(w)}
    cols = [ids[tuple(y)] for y in np.where(ordered == 0, 4, ordered)]
    embed = np.eye(len(w))[cols] / np.sqrt(2)
    np.testing.assert_allclose(embed.T @ embed, np.eye(len(w)), atol=1e-14)
    assert np.linalg.norm(embed @ d - a @ embed) < 1e-11
    assert np.linalg.norm(embed @ u - b @ embed) < 1e-11
    _, _, d0, u0 = p.part(5, 1, 0, 1)
    _, _, d1, u1 = p.part(5, 1, 1, 0)

    # The same charged positions need not have the same lexical index.
    def sorted_side(upper):
        y = p.part(5, 1, upper, 1 - upper)[0]
        return np.argsort(np.where(y == 0, 4, y) @ (6 ** np.arange(4, -1, -1)))

    a0, a1 = sorted_side(0), sorted_side(1)
    for m0, m1 in zip([*d0, u0], [*d1, u1], strict=True):
        assert np.linalg.norm(m0[np.ix_(a0, a0)] - m1[np.ix_(a1, a1)]) < 1.0e-11
