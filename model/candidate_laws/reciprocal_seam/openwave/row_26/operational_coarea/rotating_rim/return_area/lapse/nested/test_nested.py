"""Rebuild the apertures by connectivity, and their returns by normal modes."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.sparse.csgraph import shortest_path

from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.rotating_rim.return_area.lapse.nested import (
    measure as m,
)

HERE = Path(__file__).parent
DATA = json.loads((HERE / "readings.json").read_bytes())
FLASH = (HERE.parent.parent / "listen.json").read_bytes()
PILOT = 4 * np.pi * np.sqrt(3)


def diagnose(ch, home, session):
    a = ch.area()
    roots = np.unique(ch.face[3 * home : 3 * home + 3])
    assert roots.tolist() == session["roots"] and roots[0] >= 0
    gram = (ch.C.T @ ch.C).toarray()
    d = shortest_path(gram != 0, indices=roots, unweighted=True)
    radius = d.min(axis=0).astype(int)
    route = roots[d.argmin(axis=0)]
    events = np.array(session["events"])
    f, g, n, t, u, out, back = events.T
    np.testing.assert_array_equal(f, np.flatnonzero(radius))
    np.testing.assert_array_equal(g, route[f])
    np.testing.assert_array_equal(n, radius[f])
    assert np.min(events[:, -2:]) > DATA["threshold"]
    np.testing.assert_array_equal(t, 2 * n)
    np.testing.assert_array_equal(u, t + DATA["dwell"])
    assert np.all(abs(a[f] * out - a[g] * back) <= 0.5 * (a[f] + a[g]) + 1e-4)

    def cum(w):
        return np.bincount(radius, weights=w).cumsum()

    np.testing.assert_array_equal(cum(None), session["count"])
    np.testing.assert_allclose(6 * cum(a), session["corner_count"], atol=1e-8)
    corner = np.where(ch.face >= 0, radius[np.maximum(0, ch.face)], -1)
    assert (
        sha256(corner.astype("<i4").tobytes()).hexdigest()
        == session["corner_layer_sha256"]
    )
    v, U = np.linalg.eigh(gram / np.sqrt(np.outer(a, a)))
    assert abs(v[0]) < 1e-12 and 0 < v[1] < v[-1] < 36
    v = v[1:]
    participation = np.stack([cum(w) for w in (U[:, 1:] ** 2).T])
    theta = np.arccos(1 - v / 18)
    series = np.sin(np.outer(np.arange(449), theta)) * (-v / (3 * np.sin(theta)))
    np.testing.assert_allclose(
        np.asarray(session["mean_return"]) / DATA["scale"],
        (series @ participation).T,
        rtol=0,
        atol=2e-9,
    )
    area = []
    for z in DATA["filters"]:
        s = 9 * (1 - z) ** 2 / z
        area.append(PILOT * (s / (v + s) ** 2 @ participation))
    return np.array(area)


@pytest.mark.collider
def test_independent_reconstruction():
    assert sha256(FLASH).hexdigest() == DATA["listening_sha256"]
    build, _, _ = m.collider()
    for panel, flash in zip(DATA["panels"], json.loads(FLASH)["panels"], strict=True):
        home = panel["home"]
        net, _ = m.release({59: 1, 22: 2}[home], home)
        if panel["full"]:
            net["enrolled"][:] = True
        tables = []
        for session in panel["sessions"]:
            closed = session["closed"]
            wires = (
                m.open_all(net, home) if closed is None else m.enroll(net, home, closed)
            )
            ch = build(wires, observer=home)
            area = diagnose(
                ch,
                home,
                dict(session, corner_layer_sha256=panel["corner_layer_sha256"]),
            )
            tables.append(area)
            assert session["corner_count"] == panel["sessions"][0]["corner_count"]
            assert session["whole_loop"] == panel["sessions"][0]["whole_loop"]
        q = Q(31, 256)

        def average(bank):
            weights = []
            for session in panel["sessions"]:
                mask = [int(session["closed"] == c) for c in panel["peers"]]
                row = next(a for a in flash["rows"] if a["mask"] == mask)
                assert all(row["heard"])
                k = sum(mask)
                birth = (
                    1 if bank is None else (1, *map(Q, bank["vacancy"]))[row["first"]]
                )
                weights.append(q**k * (1 - q) ** (3 - k) * birth)
            w = [x / sum(weights) for x in weights]
            if bank is not None:
                assert w[1] == Q(bank["y_absent"])
            return sum(float(x) * y for x, y in zip(w, tables, strict=True))

        areas = [average(bank) for bank in [*flash["predictions"][:3], None]]
        for name, area in zip(
            ["low", "uniform", "high", "area_without_trigger"], areas, strict=True
        ):
            np.testing.assert_allclose(area, panel[name], atol=6e-9, rtol=0)
        base, y, b, c = tables
        slope = (base - y) - 31 / 287 * (2 * base - b - c)
        np.testing.assert_allclose(slope, panel["slope"], atol=2e-8, rtol=0)
        lo, ref, hi, _ = areas
        for gap, label in [
            (np.sqrt(lo) - np.sqrt(hi), "gap_ratio"),
            (slope / np.sqrt(ref), "tangent_ratio"),
        ]:
            assert np.all(gap > 0) and np.all(np.diff(gap, axis=1)[:, -2:] < 0)
            np.testing.assert_allclose(
                gap[:, 1:] / gap[:, :-1], panel[label], atol=3e-7, rtol=0
            )


def test_margin_and_controls():
    assert DATA["threshold"] == 10 and DATA["scale"] == 10**11 and DATA["dwell"] == 2
    count, growing = 0, 0
    # Per mode |B_t| <= 12 t. Sum the omitted series and its first derivative.
    for z in DATA["filters"]:
        s = 9 * (1 - z) ** 2 / z
        sp = 9 * (1 / z**2 - 1)
        k = 449
        tail = 12 * 162 * z**k * (k / (1 - z) + z / (1 - z) ** 2)
        dtail = (
            12
            * 162
            * z ** (k - 1)
            * (k * k / (1 - z) + 2 * k * z / (1 - z) ** 2 + z * (1 + z) / (1 - z) ** 3)
        )
        r = 0.5 / DATA["scale"]
        assert (
            PILOT / 3 * ((tail + r / (1 - z)) / s + (dtail + r / (1 - z) ** 2) / sp)
            < 5.4e-9
        )
    for panel in DATA["panels"]:
        for run in panel["sessions"]:
            assert run["count"][-1] <= 162
            count += len(run["events"])
        lo, hi = (np.array(panel[x]) for x in ["low", "high"])
        e = 6e-9
        upper = np.sqrt(lo + e) - np.sqrt(hi - e)
        lower = np.sqrt(lo - e) - np.sqrt(hi + e)
        assert np.min(lower) > 0
        assert np.min(lower[:, -3:-1] - upper[:, -2:]) > 1.2e-6
        growing += np.count_nonzero(lower[:, 1:] > upper[:, :-1])
    assert count == 1260 and growing == 6


@pytest.mark.parametrize("mu", [0.10, 0.05, 0.01])
def test_static_optical_radar(mu):
    """Independent radial time integrals. The inner offset is free in each case."""

    def radar(mass, target):
        ref = np.sqrt(1 - 2 * mass / 24)
        radius = brentq(lambda r: ref * r / np.sqrt(1 - 2 * mass / r) - target, 3, 7)

        def profile(delta):
            r = brentq(
                lambda x: ref * quad(lambda t: 1 / (1 - 2 * mass / t), radius, x)[0]
                - delta,
                3,
                16,
            )
            return ref * r / np.sqrt(1 - 2 * mass / r)

        return np.array([profile(x) for x in [0, 2, 4, 8]])

    gap = radar(0.05, 5.1) - radar(mu, 5)
    assert gap[0] > 0
    if mu >= 0.05:
        assert np.all(np.diff(gap) > 0)
    else:
        assert np.all(np.diff(gap) < 0)


def test_volume_match():
    """A constant offset in the angular radius and arbitrary interior terms drop out."""
    a, b = 4.0, 8.0
    for mu in [0.03, 0.0, -0.03]:
        for shift in [-1.0, 1.0]:

            def raw(r):
                return r * (shift + 16 * np.pi * mu * np.log(r))

            def matched(r):
                interior = shift + 3
                return raw(r) - 2 * (interior + quad(raw, 2, r)[0]) / r

            quotient = (b * matched(b) - a * matched(a)) / (b * b - a * a)
            assert abs(quotient - 8 * np.pi * mu) < 1e-12
            assert abs((raw(b) / b - raw(a) / a) - 2 * quotient * np.log(b / a)) < 1e-12
