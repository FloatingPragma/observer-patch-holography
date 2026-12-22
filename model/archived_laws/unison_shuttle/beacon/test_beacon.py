"""Offline checks of held predictions on the short archive and L3 receipts."""

from hashlib import sha256
from itertools import product
import json
from math import erfc, fsum, sqrt

import numpy as np
import pytest
from scipy.special import gammainc, gammaincc

from .. import records
from ..cycles import prices
from ..transit import surveys
from . import beacon, drive, early


@pytest.fixture(scope="module")
def short():
    # Use a different, locally bundled complete settlement for reader checks.
    name = "shuttle/L2-117093/quiet"
    pin = json.loads((records.ROOT / "manifest.json").read_bytes())["cases"][name]
    info, tape, _, _ = records.receive(records.ROOT, name, pin)
    graph, _, _, u, _, x = drive.paths.arrangements(info, tape["lab"])
    geometry = {
        key: info[key] for key in ("level", "faces", "neighbors", "partners", "ballots")
    }
    f = (x - u)[:9].astype("<i2")
    assert graph.pair[1].tolist() == [0, 16] and f[2, 1] == 1
    source = (geometry, tape["lo"][0] - tape["hi"][0], f, 1)
    methods = [drive.forecasts(source, mode, 3, 10) for mode in (False, True)]
    return source, graph, methods


def test_shifts_only_move_the_selected_contribution(short):
    (_, _, f, e), _, _ = short
    before = f.copy()
    for key, delta in dict(
        recorded=[0, 0, 0], omit=[0, -1, 0], advance=[1, -1, 0], delay=[0, -1, 1]
    ).items():
        change = np.zeros_like(f)
        change[1:4, e] = delta
        np.testing.assert_array_equal(drive.driven(f, e, key, 3), before + change)
    np.testing.assert_array_equal(f, before)
    with pytest.raises(ValueError):
        drive.driven(f, e, "other", 3)


@pytest.mark.parametrize("independent", [False, True])
def test_forecasts_use_only_prior_words(short, independent):
    (geometry, contrast, f, edge), _, methods = short
    # The opening and pre-kick loops at 7 cannot use the current on 7.
    # A one-unit perturbation there first appears on the opening at 8.
    altered = f.copy()
    altered[6, edge] += 1
    candidate = drive.forecasts((geometry, contrast, altered, edge), independent, 3, 10)
    for key, (y, x) in methods[independent].items():
        a, b = candidate[key]
        assert y.shape == (7, 480) and x.shape == (7, 162, 4)
        np.testing.assert_array_equal(a[:4], y[:4])
        np.testing.assert_array_equal(b[:4], x[:4])
        assert a[4, edge] - y[4, edge] == pytest.approx(1.0)
        assert np.any(b[4] != x[4])


def test_two_solvers_and_local_balance(short):
    (_, _, f, edge), graph, methods = short
    kick = prices.kick_matrix(graph)
    for key, (y, x) in methods[0].items():
        for k, first in enumerate((y, x)):
            np.testing.assert_allclose(first, methods[1][key][k], rtol=0, atol=1e-11)
        # First forecast at 4 uses gains through 3, next uses the gain on 4.
        current = drive.driven(f, edge, key, 3)[3:]
        turn = (2 * x[:-1, :, 1] - 3 * x[:-1, :, 3]) / 5
        np.testing.assert_allclose(
            np.diff(y, axis=0), current - (kick @ turn.T).T, atol=1e-11
        )
    y, x = methods[0]["recorded"]
    a, b = methods[0]["omit"]
    expected = np.zeros(y.shape[1])
    expected[edge] = 1
    np.testing.assert_allclose(y[0] - a[0], expected, atol=1e-12)
    signs = kick.getrow(edge).toarray().ravel()
    for col, scale in ((0, 9), (2, -6)):
        ref = b[0, :, col] + 1j * b[0, :, col + 1]
        result = x[0, :, col] + 1j * x[0, :, col + 1]
        np.testing.assert_allclose(
            result, ref * np.exp(1j * np.sign(signs) / scale), atol=1e-12
        )


def test_support_detects_premature_change(short):
    (geometry, _, _, edge), _, methods = short
    addresses = drive.addresses(geometry, edge)
    checked = [beacon.cone_check(p, addresses, edge, length=7) for p in methods]
    assert checked[0] == checked[1]
    for instrument in (0, 1):
        p = {key: tuple(a.copy() for a in pair) for key, pair in methods[0].items()}
        far = np.argmax(addresses[1 + instrument])
        p["omit"][instrument][0, far] += 1
        with pytest.raises(ValueError, match="dependency"):
            beacon.cone_check(p, addresses, edge, length=7)


def test_projection_sign_noise_and_zero_direction():
    p = np.array([[1.0, 2.0], [3.0, 4.0]])
    y = p + np.array([[1.0, -2.0], [2.0, 3.0]])
    forecast = dict(recorded=p, omit=0 * p, advance=p + 2, delay=p)
    row = beacon.test(y, forecast)
    assert row["power"] == pytest.approx(6)
    assert row["tail"] == pytest.approx(
        8 * np.exp(-3)
    )  # upper chi-square tail twice, df=4
    assert row["tests"]["delay"] == [0, None, None]
    for key in ("omit", "advance"):
        q = forecast[key]
        d = p - q
        scale = sqrt(3 * np.sum(d**2))
        expected = [scale / 3, np.sum(d * (y - p)) / scale, np.sum(d * (y - q)) / scale]
        assert row["tests"][key] == pytest.approx(expected)


def test_late_receipt_and_numerical_exclusion():
    data = json.loads((drive.HERE / "beacon.json").read_bytes())
    assert (
        data["plan"] == sha256((drive.HERE / "BEACON_PLAN.md").read_bytes()).hexdigest()
    )
    assert (
        data["manifest"]
        == drive.SURVEY
        == sha256((surveys.ARCHIVES[-1][1] / "manifest.json").read_bytes()).hexdigest()
    )
    assert data["inputs"]["edge"] == 964
    assert data["alpha"] == 0.01 / (7 * 7 * 2 * 2 * 7)
    assert erfc(data["limit"] / sqrt(2)) == pytest.approx(data["alpha"], rel=1e-10)
    groups = (0, 1, 2, 4, 8, 12, "home")
    sensors = {
        "electric": [11, 29, 103, 384, 495, 898, 3],
        "loop": [8, 32, 124, 488, 660, 1256, 12],
    }
    results = data["rows"]
    keys = {(row["instrument"], row["ring"], tuple(row["window"])) for row in results}
    assert keys == set(product(sensors, groups, beacon.WINDOWS))
    assert len(keys) == len(results) == 98
    rejected = {"native": 0, "independent": 0}
    for row in results:
        start, stop = row["window"]
        n = sensors[row["instrument"]][groups.index(row["ring"])] * (stop - start + 1)
        assert n == row["count"]
        assert row["gap"]["recorded"] > 0.1
        for method in rejected:
            result = row[method]
            a, b = n / 2, result["power"] / 2
            p = 2 * min(gammainc(a, b), gammaincc(a, b))
            assert result["tail"] == pytest.approx(p, rel=1e-10, abs=1e-300)
            rejected[method] += int(p < data["alpha"])
            for strength, baseline, other in result["tests"].values():
                if not strength:
                    assert baseline is None and other is None
                else:
                    assert other == pytest.approx(fsum((baseline, strength)))
                    if method == "native":
                        assert abs(baseline) < data["limit"]
    assert rejected == {"native": 0, "independent": 73}


def test_early_reader_blind_to_held_meters(monkeypatch):
    # Exercise the early reader on a real smaller settlement. Changing
    # only the held readings must leave all inputs to the forecasts alone.
    name = "shuttle/L2-117093/quiet"
    pin = json.loads((records.ROOT / "manifest.json").read_bytes())["cases"][name]
    info, tape, _, _ = records.receive(records.ROOT, name, pin)
    monkeypatch.setattr(
        surveys, "open_survey", lambda root, receiver: (info, tape, "bundled")
    )
    source, details, _, obs = early.read(None, 0)
    assert (details["edge"], details["label"], details["gain"]) == (37, 2, -1)
    assert details["other"] is None
    tape = {k: v.copy() for k, v in tape.items()}
    for k in ("lo", "hi", "rate"):
        tape[k][2:] += 2
    second, again, _, held = early.read(None, 0)
    assert details == again
    for a, b in zip(source[1:], second[1:], strict=True):
        np.testing.assert_array_equal(a, b)
    for a, b in zip(obs, held, strict=True):
        np.testing.assert_allclose(b - a, 2)
    controls = early.controls(source, details)
    assert set(controls) == set(early.MODELS)
    difference = controls["reverse"] - controls["recorded"]
    assert np.count_nonzero(difference) == 1 and difference[1, 37] == 2


def test_other_source_preserves_primary(short):
    source, _, _ = short
    _, _, f, edge = source
    other = int(np.flatnonzero(f[2])[1])
    out = early.controls(source, dict(label=3, other=other))
    for name, sign in (("omit_far", 0), ("reverse_far", -1)):
        assert out[name][2, edge] == f[2, edge]
        assert out[name][2, other] == sign * f[2, other]
        assert np.count_nonzero(out[name] != f) == 1


def test_early_records_and_decisions():
    data = json.loads((drive.HERE / "early.json").read_bytes())
    assert (
        data["plan"] == sha256((drive.HERE / "EARLY_PLAN.md").read_bytes()).hexdigest()
    )
    assert data["alpha"] == 0.01 / (4 * 2 * 10 * 5 * 2 * 13)
    z = data["limit"]
    assert erfc(z / sqrt(2)) == pytest.approx(data["alpha"], rel=1e-10)
    groups = (0, 1, 2, 4, 8, 12, "home", "local0", "local1", "local2")
    anchors = ((8, 327), (16, 26), (30, 55), (38, 126))
    resolved_counts = ((5, 9), (6, 8), (6, 8), (6, 10))
    for (seed, report), (key, pin), pair, counts in zip(
        data["histories"].items(),
        surveys.ARCHIVES,
        anchors,
        resolved_counts,
        strict=True,
    ):
        assert seed in key
        assert (
            report["manifest"]
            == sha256((pin / "manifest.json").read_bytes()).hexdigest()
        )
        assert report["label"] == 2 and (report["edge"], report["other"]) == pair
        rows = report["rows"]
        indexed = {(r["instrument"], r["ring"], tuple(r["window"])): r for r in rows}
        assert len(indexed) == len(rows) == 100
        for r in rows:
            # Both unmodified calculations must survive the residual power
            # and every projection, including comparisons with remote drives.
            assert max(r["gap"].values()) < 0.1
            decisions = []
            models = {"omit", "advance", "delay", "reverse"}
            extras = {"omit_far", "reverse_far"} if r["ring"] == 12 else set()
            assert set(r["gap"]) == models | extras | {"recorded"}
            for method in ("native", "independent"):
                score = r[method]
                a, b = r["count"] / 2, score["power"] / 2
                p = 2 * min(gammainc(a, b), gammaincc(a, b))
                assert score["tail"] == pytest.approx(p, rel=1e-10)
                assert p > data["alpha"]
                assert set(score["tests"]) == models | extras
                for name, (strength, residual, alternative) in score["tests"].items():
                    if strength:
                        assert abs(residual) < z
                        assert alternative == pytest.approx(residual + strength)
                    else:
                        assert residual is None and alternative is None
                    if name in models:
                        decisions.append(bool(strength and alternative > z))
            assert r["resolved"] == all(decisions) == early.success(r)
        for instrument, n, columns in zip(
            ("electric", "loop"), counts, (1920, 642 * 4), strict=True
        ):
            assert (
                sum(r["resolved"] for r in rows if r["instrument"] == instrument) == n
            )
            for window in beacon.WINDOWS[:5]:
                panel = [indexed[instrument, g, window] for g in groups]
                length = window[1] - window[0] + 1
                assert sum(r["count"] for r in panel[:6]) == length * columns
                assert sum(r["count"] for r in panel[7:]) == panel[6]["count"]
                for method in ("native", "independent"):
                    local = fsum(r[method]["power"] for r in panel[7:])
                    assert local == pytest.approx(panel[6][method]["power"])
