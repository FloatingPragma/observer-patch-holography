"""Regression, withheld channels and an independent post-score input audit."""

import json
from math import log, sqrt
import numpy as np
import pytest

from ...chime import ports
from ...unison_loom import balance, connection
from ...unison_reply import front
from ...unison_spindle.law import G
from ..echo import flux_runs, paths, release, repeat
from ..echo.test_echo import compare
from . import (
    acquire,
    bearing,
    bearing_runs,
    chain,
    chart,
    depth,
    energy,
    matched,
    remote,
    remote_score,
    steer,
)


def check(module):
    r = module.report()
    saved = acquire.HERE / (module.__name__.split(".")[-1] + ".json")
    compare(r, json.loads(saved.read_bytes()))
    return r


def test_departures():
    r = check(steer)
    assert (r["runs"], r["seals"], r["distinct"]) == (816, 16320, 816)
    assert 0 < r["alpha"] < 2 / 15
    for q in (-1, 1):
        assert r["control_means"][str(q)][::2] == [-3 * q / 8, 3 * q / 8]
        assert r["tally"][str(q)]["changes"] > 0
    assert r["interval"][0] <= r["changes"] <= r["interval"][1]
    assert r["log_vs"]["no_pulse"] < log(100) < r["log_vs"]["reverse_pulse"]
    assert r["max_error"] < 1e-9
    assert steer.probability(0) == pytest.approx(0, abs=1e-12)


def test_work_and_stock():
    r = check(energy)
    for key, n in zip(("immediate", "held", "repeat"), (163, 153, 212), strict=True):
        m = r[key]["motion"]
        assert m["n"] == n
        assert all(
            m["log_vs_" + k] > log(100)
            for k in ("zero", "longitudinal", "constant", "reverse")
        )
        a = r[key]["all_released"]
        assert a["plus_half"] + a["minus_half"] == a["odd"]
        assert a["conditional_surprise"] == pytest.approx(
            48 * log(2) * a["innovation_cost"]
        )
    assert r["probe"]["common"] == 74
    assert all(row["log_vs_zero"] < 0 for row in r["probe"]["work"].values())
    for generator in (ports.H[1], front.field.Y):
        np.testing.assert_allclose(G @ generator, generator @ G, atol=1e-12)
    assert np.linalg.norm(G @ ports.H[0] - ports.H[0] @ G) > 0.01
    z = check(matched)
    assert z["fresh"]["on_43"]["nonzero"]["field"] == 56
    assert z["fresh"]["all"]["fourth"] == 184
    assert abs(z["trial_0"]["field"]) / 2 > 0.034


def test_remote():
    r = check(remote_score)
    assert (r["runs"], r["distinct"], r["seals"]) == (384, 384, 7680)
    assert r["sign"]["tail"] < 0.01 < r["presence"]["tail"]
    assert r["maximum_error"] < 1e-8 and r["movement"]["by_q"] == [0, 6]
    assert min(r["log_vs"].values()) > log(100)
    h = check(chain)
    assert h["determinant"] == -8 and h["paired_error"] < 1e-8
    assert (
        h["controls"]["linear"]["observed_log_ratio"]
        < log(100)
        < h["controls"]["two"]["observed_log_ratio"]
    )
    assert h["exact"]["correct"] == r["sign"]["correct"]


def test_location():
    r = check(bearing)
    assert r["sweep"] == 48 and r["n"] == 256 and r["paired_error"] < 1e-8
    assert [z["distinct"] for z in r["results"].values()] == [42, 46, 48, 48]
    assert r["results"]["local"]["alias_gap"] < 1e-8 < r["results"]["two"]["alias_gap"]
    assert r["improvement"]["tail"] > 0.01
    assert (
        r["log_ratios"]["held_vs_local"] < log(100) < r["log_ratios"]["held_vs_prior"]
    )
    assert set(bearing.CHANNELS["two"]).isdisjoint([1, 13])
    # The held measurement must not affect this forecast.
    _, (i, t, _) = next(bearing_runs.load())
    c = balance.loops(i, balance.design(i)[0]).astype(int)
    mu = bearing.forecasts(c)
    x = bearing.read(t)
    p, a, _ = bearing.predict(x, mu)
    x[:, [1, 13]] += 99
    q, b, _ = bearing.predict(x, mu)
    np.testing.assert_array_equal(a, b)
    assert p["two"] == q["two"]


def test_recovered_chart_and_quiet_return():
    a = check(chart)
    assert a["dimension"] == 3 and a["templates"] == 60 and len(a["unseen"]) == 13
    assert max(a[k] for k in a if k.endswith("_error")) < 1e-8
    assert min(a["later_log_vs"].values()) > log(100)
    b = check(depth)
    assert b["rank"] == 11 and b["residual_max"] < 1e-8 < b["contrast_control_min"]
    assert a["later_log_vs"]["prior"] == pytest.approx(b["independent_late_vs_prior"])
    # Relabel each ring and change its orientation. Only the order of
    # the recovered Gram data should change.
    rng = np.random.default_rng(8)
    p = rng.permutation(12)
    s = rng.choice([-1, 1], 12)
    m = np.array(a["matrix"])[np.ix_(p, p)] * np.outer(s, s)
    _, v = chart.directions(m)
    np.testing.assert_allclose(v @ v.T, np.array(a["gram"])[np.ix_(p, p)], atol=1e-10)


def raw(rng):
    return (
        rng.normal(size=(2, 30)) * sqrt(6),
        rng.normal(size=(12, 4)) * sqrt(3),
        rng.normal(size=30) * sqrt(3),
    )


@pytest.mark.parametrize("reader", [acquire, remote, bearing_runs])
def test_inputs_after_scoring(reader):
    # Input audit only. Use independent raw draws, no draw from Opening.
    for case, (name, (i, t, h)) in zip(reader.cases(), reader.load(), strict=True):
        assert name == case[0]
        short = reader is acquire
        control = short and case[1] == 0
        n = case[2] if short else case[1]
        rng = np.random.default_rng([reader.SEED, *([case[1]] if short else []), n, 1])
        c = balance.loops(i, balance.design(i)[0])
        f = front._gains(front.field.layout(i), front._words(i), t["lab"])
        start = (3 if control else 2) if short else 25
        noise = []
        u = np.zeros(30)
        e = np.zeros(30)
        channels = []
        for k, g in enumerate(f):
            opening, ring, end = raw(rng)
            if control and k == 1:
                end[acquire.EDGES[0]] = np.array([-0.03, 0.03, 0]) * acquire.OUT[0]
            v = u @ c
            rates = np.column_stack(
                (
                    3 * np.cos(v / 3),
                    3 * np.sin(v / 3),
                    2 * np.cos(v / 2),
                    -2 * np.sin(v / 2),
                )
            )
            noise.append(np.r_[opening.mean(0) + e, (rates + ring).ravel()])
            e += g - c @ depth.force(v)
            u += e / 3
            channels.append(np.r_[opening[0] - opening[1], e + end])
        a = np.asarray(noise)
        b = np.asarray(channels)
        np.testing.assert_allclose(
            (t["lo"] + t["hi"]) / 2, a[:, :30], atol=1e-10, rtol=0
        )
        np.testing.assert_allclose(
            t["rate"].reshape(len(h), -1), a[:, 30:], atol=1e-10, rtol=0
        )
        np.testing.assert_allclose(t["close"], b[:, 30:], atol=1e-10, rtol=0)
        np.testing.assert_allclose(
            (t["lo"] - t["hi"])[start:], b[start:, :30], atol=1e-10, rtol=0
        )
        assert i["stop_flags"][-1] == 0 and len(h) > start - 1


def test_unambiguous_release_meter_noise():
    for source, start in ((release, 4), (flux_runs, 64), (repeat, 4)):
        for name, (i, t, h) in source.load():
            rng = np.random.default_rng([202612205, int(name), 1])
            noise = np.zeros_like(t["close"])
            for k in range(4, len(h)):
                opening, _, end = raw(rng)
                noise[k] = (opening.mean(0) + end) / 12
            mesh, gains, level = energy.electric(i, t)
            measured = ((t["lo"] + t["hi"]) / 2 + t["close"]) / 12
            true = (level[:-1] + level[1:]) / 12
            # The independent Taylor drift and the native block eigensolver
            # diverge slightly over long holds. Also check the exact native
            # operation order, reconstructed solely from the delivered inputs.
            step = connection.Mesh(i)
            z = np.expm1(1j * (np.sqrt(connection.S) * (t["lo"][0] - t["hi"][0]) / 2))[
                :, None, None
            ]
            u = np.eye(5) + z * ports.P[mesh.port] + z.conj() * ports.Q[mesh.port]
            e = np.zeros_like(u)
            native = [connection.central(e)]
            for gain in gains:
                u, e = step.step(u, e, gain)
                native.append(connection.central(e))
            reference = (np.array(native[:-1]) + np.array(native[1:])) / 12
            np.testing.assert_allclose(
                (measured - noise)[start:], reference[start:], rtol=0,
                atol=1e-9 if start == 64 else 1e-12,
            )
            np.testing.assert_allclose(
                reference[start:],
                true[start:],
                rtol=0,
                atol=1e-9 if start == 64 else 1e-12,
            )
            for k, a, b, f in paths.ancestry(i, t["lab"], start)["motions"]:
                assert abs(f) == 1 and any((row == [a, b]).all() for row in mesh.pair)
