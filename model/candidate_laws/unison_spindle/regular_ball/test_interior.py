"""Record provenance, independent field solution, metric and interpretation tests."""

import json
import numpy as np
import pytest
from scipy.linalg import block_diag
from scipy.special import spherical_jn

from ...unison_loom import moment_map, relativity as kg
from .. import clock_trial, field_transfer
from ..wall_balance import arrivals, power
from . import drive, generate, hidden, independent, measure, station, waves


def saved(name):
    return json.loads((drive.HERE / (name + ".json")).read_bytes())


def inputs():
    base = drive.HERE / "sample"
    for key, row in power.manifest(base, drive.SAMPLE).items():
        info, tape, _ = clock_trial.read(base, key, row)
        yield key, row, info, tape


def test_new_law_receipts():
    expected = {f"L2-{seed}": stock for seed, stock in generate.seeds()}
    book = saved("sample/arrivals")
    assert len(book) == len(expected) == 8
    for key, row, info, tape in inputs():
        assert info["initial_loads"] == expected[key]
        assert len(book[key]["seals"]) == 320
        assert "seed" not in info
        assert info["passes"] == len(tape["close"]) == book[key]["stop"]
        assert row["receipts"][0]["active_sha256"] == book[key]["active"]
    key = next(iter(book))
    folder = drive.HERE / "sample"
    row = power.manifest(folder, drive.SAMPLE)[key]
    assert arrivals.all_homes(folder / "records" / key, row) == book[key]


def test_no_closing_or_future_input():
    key, _, info, tape = next(inputs())
    layout = {k: info[k] for k in drive.LAYOUT}
    delta = tape["lo"] - tape["hi"]
    with pytest.raises(ValueError):
        drive.drive(info, delta)
    inst, x0, j, m = drive.checked(info, tape)
    cal = drive.scales(inst)
    forecast, Q, U, _ = drive.cuts(cal, x0, j, m)
    # Compare with a prefix in which the later openings are absent.
    _, _, x1, J, M = drive.drive(layout, delta[:11])
    prefix = drive.cuts(cal, x1, J, M)[0]
    np.testing.assert_allclose(prefix, forecast[:11], atol=2e-10)
    other = kg.source(
        kg.layout(info),
        np.sqrt(kg.S) * delta[0] / 2,
        kg.current(info, kg.layout(info))[:11],
        inst,
    )
    check = kg.propagate(**other, k=inst["k"]).reshape(-1, 3, 24)
    np.testing.assert_allclose(prefix, check[:, :, :8], atol=1e-8)
    y = field_transfer.projected(tape, inst)[:, :8].reshape(-1, 3, 8)
    score = (forecast - y) ** 2 * kg.S
    score[:, 1] /= inst["alpha"][:8]
    assert score.sum() == pytest.approx(
        saved("results")["panels"]["new_any"]["cases"][key]["loss"]["driven"], rel=2e-7
    )
    v, _, (_, _, _, B, *_) = cal
    electric = forecast[:, 2]
    z = x0 + kg.H * (np.cumsum(electric, axis=0) - electric / 2)
    np.testing.assert_allclose(-kg.H * B * z / v, U, atol=1e-8)
    # A prefix of the incoming waves suffices on the larger ball.
    n, w = station.sphere_rule(16)
    n0 = moment_map.bearings(info)[0]
    for x in (np.zeros(3), n0, 1.07 * n0):
        for time in [0.0, 10.5 * v, 11 * v]:
            s = time - n @ x
            a = waves.wave(cal, Q, U, n, s)
            b = waves.wave(cal, Q[:11], U[:11], n, s)
            np.testing.assert_allclose(a, b, atol=2e-12)
            if time == 11 * v:
                expected = (
                    0
                    if not x.any()
                    else station.profiles(x[None, :], cal[2])[0] @ Q[10]
                )
                assert a @ w / (4 * np.pi) == pytest.approx(expected, abs=1e-10)
            if time == 0:
                assert not a.any()


def test_einstein_pair_and_volume():
    rng = np.random.default_rng(231)
    for _ in range(30):
        k = rng.normal(size=(2, 3))
        k /= np.linalg.norm(k, axis=1)[:, None]
        lhs, rhs = waves.check_pair(*k, *rng.normal(size=(2, 3)))
        np.testing.assert_allclose(lhs, rhs, atol=2e-11)
        assert abs(np.trace(lhs) - 2 * lhs[0, 0]) < 1e-10
    p = np.array(saved("results")["scales"]["modes"])
    for x, r in [(np.zeros(3), 1.0), (np.array([0.36, 0.48, 0.8]), station.RADIUS)]:
        A, B = station.integrate(x, r, p, 14)
        direct = waves.metric_volume(x, r, p, 13)
        np.testing.assert_allclose(block_diag(A, B), direct, atol=5e-13 * r**5)
        if r == 1:
            q, W, S = p[1], p[5], p[6]
            np.testing.assert_allclose(
                A, np.diag((q * q * W - 1 + S / 3) / 8), atol=1e-12
            )
            np.testing.assert_allclose(B, np.diag(W / 8), atol=1e-12)


def test_station_measurement():
    key, _, info, tape = list(inputs())[-1]
    inst = kg.instrument(info)
    cal = drive.scales(inst)
    a = station.read(
        info,
        tape["lo"][0] - tape["hi"][0],
        tape["close"][:-1],
        (tape["lo"][1:] + tape["hi"][1:]) / 2,
        cal,
        inst,
    )
    ref = saved("stations")["cases"][key]
    assert a["rise"]["stations"] == 139
    for kind in a:
        assert a[kind]["resolved"] == ref[kind]["resolved"]
        for name in ("home0", "home319", "whole"):
            np.testing.assert_allclose(a[kind][name], ref[kind][name], atol=5e-11)
    N = moment_map.bearings(info)
    p = cal[2]
    for who in (0, 319):
        metric = waves.metric_volume(N[who], station.RADIUS, p, 13)
        result = independent.recheck(
            [metric[None, :8, :8], metric[None, 8:, 8:]],
            *independent.layout(info),
            tape,
        )
        assert result["rise"][0] == pytest.approx(a["rise"][f"home{who}"][2], abs=2e-12)


def test_control_and_reproduction():
    ctl = hidden.example()
    r = ctl["profile"]
    assert max(abs(r[k]) for k in ("mixed", "wall", "normal")) < 1e-9
    assert abs(r["half"]) > 4 and abs(r["after"]) > 0.3
    assert ctl["first_with_extra"] > ctl["maximum"] > ctl["first"]
    assert r["norm"] == pytest.approx(1.0)
    q = np.array(r["roots"])
    beta = saved("results")["scales"]["beta"]
    assert max(abs(q * spherical_jn(1, q, True) + beta * spherical_jn(1, q))) < 1e-10
    cases = saved("stations")["cases"]
    second = saved("independent")["cases"]
    assert sum(r["rise"]["whole"][2] > 0 for r in cases.values()) == 20
    assert sum(r["rise"]["stations"] for r in cases.values()) == 1549
    for k, r in cases.items():
        for label in ("rise", "fall"):
            assert r[label]["stations"] == second[k][label]
        assert r["fall"]["stations"] == 0
    rows = [r for p in saved("results")["panels"].values() for r in p["cases"].values()]
    assert sum(r["n"] for r in rows) == 136392
    assert sum(r["raw"]["labels"] for r in rows) == station.COUNT
    assert sum(r["bound"]["closed_floor"] > r["raw"]["initial"] for r in rows) == 15
    assert sum(r["trend"]["fall"]["log_bound"] > measure.LOG_LIMIT for r in rows) == 1
    for r in rows:
        assert r["bound"]["mass_floor"] > 0
        assert r["trend"]["rise"]["log_bound"] > measure.LOG_LIMIT
        assert (
            max(r["p"]["closed"], r["p"]["no_m"]) < measure.FIT_TAIL < r["p"]["driven"]
        )
