"""End-to-end checks on the received records and separate analytic controls."""

from collections import Counter
import json
from math import log, sqrt

import numpy as np
import pytest

from ...unison.round_screen import geometry
from ...unison_loom import connection
from ...unison_reply import front, packet
from ...unison_thread.one_write import scale
from . import acquire, clock, extend, flux, flux_runs, range_fit, release, score, third


def saved(name):
    return json.loads((acquire.HERE / (name + ".json")).read_bytes())


def compare(value, reference):
    if isinstance(reference, dict):
        assert value.keys() == reference.keys()
        for key in reference:
            compare(value[key], reference[key])
    elif isinstance(reference, list):
        for v, r in zip(value, reference, strict=True):
            compare(v, r)
    elif isinstance(reference, float):
        assert value == pytest.approx(reference, rel=1e-9, abs=1e-10)
    else:
        assert value == reference


def test_echo():
    r = score.report()
    compare(r, saved("score"))
    assert (r["settled"], r["seals"], r["distinct"]) == (172, 3440, 103)
    assert (
        r["panels"]["fixed"]["tail_upper"] < 0.01 < r["panels"]["fresh"]["tail_upper"]
    )
    assert r["close_residual_span"] < 1e-12
    for name, want in (
        ("native", [28, 40, 28]),
        ("fivePlus", [28] * 3),
        ("fiveMinus", [40] * 3),
        ("fourteenPlus", [40] * 3),
    ):
        assert [r["controls"][f"{name}-{q}"]["word"] for q in (0, 1, 3)] == want
    assert Counter(r["orders"][0]) == {28: 2, 30: 2, 40: 12}
    assert Counter(r["orders"][1]) == {28: 1, 30: 1, 40: 12, 50: 1, 52: 1}
    assert 0.532 < r["best_fresh_word"] < 0.533


def test_commitments_and_round_support():
    rows = saved("receipts")["cases"]
    faces = None
    for name, (i, t, h) in acquire.load():
        assert clock.commitment(i, t, h) == rows[name]["seals"][13]["active_sha256"]
        if faces is None:
            faces = np.asarray(i["faces"])
        np.testing.assert_array_equal(i["faces"], faces)
    xyz = geometry.chart(faces).xyz
    c = 1 / sqrt(5)
    np.testing.assert_allclose(xyz[faces[13]] @ xyz[6], [c, 1, c])
    np.testing.assert_allclose(xyz[faces[5]] @ xyz[6], [-c, -1, -c])
    np.testing.assert_allclose(xyz[[8, 3]] @ xyz[[9, 1]].T, [[c, c], [c, -c]])
    for corner, edge in ((8, [9, 1]), (9, [8, 3])):
        mid = xyz[edge].sum(0)
        assert np.linalg.norm(xyz[corner] - mid / np.linalg.norm(mid)) == pytest.approx(
            range_fit.CHORD
        )


def test_reference_and_alternatives():
    _, (i, t, _) = next(acquire.load())
    m, g, u, f, _ = scale.calibrated(i, t)
    j = front._gains(m, front._words(i)[:2], t["lab"][:2])[1]
    alt = connection.Mesh(i)
    np.testing.assert_array_equal(alt.ends, m.pair)
    v, e = alt.step(u, np.zeros_like(u), g)
    x, _ = alt.step(v, e, j)
    ps = np.array([1 / 9, 1 / 9, 0, 0.37, 2])
    angles = np.array([1 / 18, 1 / 18 + 2 * np.pi, 0.2, 0.11, 6.0])
    pred, norms = third.predict(m, g, j, u, f, ps, angles)
    np.testing.assert_allclose(pred[0], connection.channels(alt.loops(x)), atol=1e-12)
    np.testing.assert_allclose(pred[1], pred[0], atol=1e-12)
    for k, (p, a) in enumerate(zip(ps, angles, strict=True)):

        def step(v, b, current):
            return v @ front.field.drift(
                (-p * b + 6 * a * current[:, None, None] * front.field.Y)
                / front.field.H
            )

        v = step(u, f, g)
        b = f + alt.force(v)
        np.testing.assert_allclose(
            norms[k], np.linalg.norm(b, axis=(-2, -1)), atol=1e-11
        )
        np.testing.assert_allclose(
            pred[k], connection.channels(alt.loops(step(v, b, g + j))), atol=1e-10
        )


def test_scale():
    r = range_fit.report()
    compare(r, saved("range"))
    assert r["sharp"]["first_floor"] < log(100) < r["projection"]["sequential_floor"]
    assert r["radius_floor"] > 1.12
    assert 2 < r["projection"]["periods"] < 2.01 < 2.18 < r["sharp"]["periods"]


def test_stationary():
    r = clock.report()
    compare(r, saved("clock"))
    assert r["stationary_controls"]["chi2"] < r["stationary_controls"]["frozen_chi2"]
    for key in ("centre", "common_cone"):
        out = r[key]
        assert out["minimum_peak"] > 1
        # Direct radial ray integral in the comparison metric.
        s, w = np.polynomial.legendre.leggauss(40)
        c = out["ordered"]
        t = out["scale"] * sqrt(1 - c) * np.sum(w / (1 - c * ((s + 1) / 2) ** 2)) / 2
        assert t == pytest.approx(out["time_bound"], abs=1e-11)
    assert r["common_cone"]["minimum_peak"] > r["centre"]["minimum_peak"]
    assert len(list(extend.load())) == 9


def test_flux():
    r = flux.report()
    compare(r, saved("flux"))
    assert r["correct"] == [32, 30, 30]
    assert r["primary_tail"] < 0.01
    for index, (i, t, h) in flux_runs.load():
        # Calibration audit after scoring. Sorting leaves every midpoint unchanged.
        rng = np.random.default_rng([202612205, int(index), 1])
        d = flux.addresses(i)
        expected = flux.THRESHOLDS + flux.ORIENTATION * h[2, 5] / 2
        for k in range(4, 64):
            errors = rng.normal(size=(2, 30)) * sqrt(6)
            rng.normal(size=(12, 4))
            closing = rng.normal(size=30) * sqrt(3)
            opening = (t["lo"][k] + t["hi"][k] - errors.sum(0)) / 2
            np.testing.assert_allclose(d @ opening, expected, atol=1e-11)
            np.testing.assert_allclose(
                d @ (t["close"][k] - closing), expected, atol=1e-11
            )


def test_free_continuations():
    r = release.report()
    compare(r, saved("release"))
    assert r["immediate"]["charge"] == [13, 14] and r["held"]["charge"] == [15, 14]
    for source, start in ((release, 4), (flux_runs, 64)):
        assert saved(source.BOOK.stem)["file"] == packet.digest(source.DATA)
        for index, (i, t, h) in source.load():
            rng = np.random.default_rng([202612205, int(index), 1])
            for k in range(4, len(h)):
                errors = rng.normal(size=(2, 30)) * sqrt(6)
                rng.normal(size=(12, 4))
                rng.normal(size=30)
                if k >= start:
                    np.testing.assert_allclose(
                        t["lo"][k] - t["hi"][k],
                        errors[0] - errors[1],
                        rtol=0,
                        atol=1e-12,
                    )
            assert sum(x == 0 for x in i["final_loads"]) == 1
            assert i["stop_flags"][-1] == 1


def test_transport():
    from . import current, paths, repeat

    compare(paths.report(), saved("paths"))
    compare(current.report(), saved("current"))
    compare(repeat.report(), saved("repeat"))


def test_current_error_and_inputs():
    from . import current, paths, repeat

    for source, start in ((release, 4), (flux_runs, 64), (repeat, 4)):
        for index, (i, t, h) in source.load():
            rng = np.random.default_rng([202612205, int(index), 1])
            uniform = np.random.default_rng([202612205, int(index), 2]).random()
            assert (h[2, 5] == 1) == (
                uniform < saved("score")["controls"]["native-0"]["p5"]
            )
            errors = {k: np.zeros_like(v) for k, v in t.items()}
            for k in range(4, len(h)):
                errors["lo"][k], errors["hi"][k] = rng.normal(size=(2, 30)) * sqrt(6)
                errors["rate"][k] = rng.normal(size=(12, 4)) * sqrt(3)
                errors["close"][k] = rng.normal(size=30) * sqrt(3)
                if k >= start:
                    np.testing.assert_allclose(
                        t["lo"][k] - t["hi"][k],
                        errors["lo"][k] - errors["hi"][k],
                        rtol=0,
                        atol=1e-12,
                    )
            steps = paths.ancestry(i, t["lab"], start)["motions"]
            info, reading = current.meter(i, t, steps)
            _, error = current.meter(i, errors, steps)
            assert reading - error == pytest.approx(info, rel=0, abs=1e-10)
