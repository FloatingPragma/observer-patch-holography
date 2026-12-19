"""Regression checks on the primary 157 forecasts and their sealed release signs."""

import json
from math import log

import numpy as np
import pytest

from . import archive, blind, orbit, score


def _frozen():
    return json.loads((archive.HERE / "calibration.json").read_bytes())


def _compare(actual, expected):
    if isinstance(expected, dict):
        assert actual.keys() == expected.keys()
        for k in expected:
            _compare(actual[k], expected[k])
    elif isinstance(expected, list):
        for x, y in zip(actual, expected, strict=True):
            _compare(x, y)
    elif isinstance(expected, float):
        assert actual == pytest.approx(expected, abs=1e-7, rel=1e-8)
    else:
        assert actual == expected


def test_score_all_sealed_releases():
    data = _frozen()
    actual = score.report()
    _compare(actual, json.loads((archive.HERE / "results.json").read_bytes()))
    assert data["radius"] == pytest.approx(0.871)
    for level, count, plus, positions in (("L3", 323, 73, 6943), ("L2", 231, 50, 4823)):
        block = actual["panels"][level]
        primary = block["primary"]
        assert (primary["n"], primary["plus"], primary["positions"]) == (
            count,
            plus,
            positions,
        )
        assert not primary["flag"]
        assert block["above"] == dict(
            total=True, shell=False, stopped=True, moving=True, cost=level == "L3"
        )
        # A rejected fixed shell does not exclude every fractional radius.
        region = block["calibrated"]
        assert not region["excluded"] and region["inside"]
        assert not any(a <= data["radius"] <= b for a, b in region["possible"])

        trials = []
        for name, record in data["panels"][level]["starts"].items():
            signs = archive.answers(name)
            selected = block["actual"][name]
            assert len({(r["t"], r["j"]) for r in selected}) == record["n"]
            for pred, receipt in zip(record["rows"], selected, strict=True):
                assert all(pred[k] == receipt[k] for k in ("origin", "t", "j"))
                y = int(signs[pred["t"] - 1, pred["j"]])
                assert abs(y) == 1 and y == receipt["sign"]
                trials.append((pred, y))
        assert len(trials) == count and sum(y > 0 for _, y in trials) == plus

        # Rebuild the panel products directly from each forecast's two outcomes.
        positive = np.array([y > 0 for _, y in trials])

        def chance(key):
            p = np.array([r[key] for r, _ in trials])
            return np.where(positive, p, 1 - p)

        for target, num, den in (
            ("total", "meter", "shell"),
            ("shell", "shell", "meter"),
            ("unit_total", "unit", "unit_shell"),
            ("unit_shell", "unit_shell", "unit"),
        ):
            lhs = np.log(chance(num) - 1e-7).sum() - np.log(chance(den) + 1e-7).sum()
            assert primary["fixed"][target] == pytest.approx(lhs, abs=1e-9)
        for rival in orbit.RIVALS:
            w = [r["rivals"][rival]["weight"][int(y > 0)] for r, y in trials]
            assert primary["robust"][rival] == pytest.approx(np.log(w).sum(), abs=1e-9)
            assert block["above"][rival] == (np.log(w).sum() > log(600))

        # Independent convolution of the conditional Bernoulli polynomials.
        pmf = np.array([1.0])
        for r, _ in trials:
            pmf = np.convolve(pmf, [1 - r["unit"], r["unit"]])
        nominal = min(1.0, 2 * pmf[: plus + 1].sum(), 2 * pmf[plus:].sum())
        lower, upper = primary["count_tail"]
        assert lower - 1e-12 <= nominal <= upper + 1e-12


def test_one_complete_forecast_without_signs(monkeypatch):
    key = "L2-1572001"
    expected = _frozen()["panels"]["L2"]["starts"][key]

    def forbidden(*args, **kwargs):
        pytest.fail("outcomes cannot enter the forecast")

    # Forbid even transient loading of the outcome member of the common NPZ.
    getitem = np.lib.npyio.NpzFile.__getitem__

    def filtered(self, name):
        if name in ("hand", "hand.npy"):
            forbidden()
        return getitem(self, name)

    monkeypatch.setattr(np.lib.npyio.NpzFile, "__getitem__", filtered)
    monkeypatch.setattr(archive, "answers", forbidden)
    info, tape = archive.inputs(key)
    assert set(tape) == {"lo", "hi", "lab"} and "seed" not in info
    _, actual, _ = blind.predict(info, tape, blind.basis(key))
    assert actual["n"] == expected["n"]
    assert actual["direct_error"] < 1e-7 and actual["modal_error"] < 1e-8
    for k in ("gain", "se"):
        assert actual[k] == pytest.approx(expected[k], abs=1e-9, rel=1e-9)
    for a, b in zip(actual["rows"], expected["rows"], strict=True):
        assert "sign" not in a and "sign" not in b
        for k in ("origin", "q", "j", "t", "ambiguous", "positions", "index"):
            assert a[k] == b[k]
        for k in ("unit", "unit_shell", "meter", "shell", "energy"):
            assert a[k] == pytest.approx(b[k], abs=1e-8, rel=1e-8)
        for name in orbit.RIVALS:
            current, prior = a["rivals"][name], b["rivals"][name]
            assert current["fixed"] == pytest.approx(prior["fixed"], abs=1e-8)
            # Numerical optimization can return different points on a flat disk.
            # Compare the actual outcome weights and check feasibility separately.
            assert np.linalg.norm(current["mixture"]) <= 1 + 1e-10
            assert np.all(np.array(current["weight"]) > 0)
            np.testing.assert_allclose(
                current["weight"], prior["weight"], atol=2e-5, rtol=2e-5
            )
            assert current["mean_log"] == pytest.approx(prior["mean_log"], abs=2e-5)


def test_answer_and_calibration_controls(monkeypatch):
    start = _frozen()["panels"]["L2"]["starts"]["L2-1572001"]
    row = max(start["rows"], key=lambda x: abs(x["meter"] - x["shell"]))
    with pytest.raises(ValueError, match="measured sign"):
        score.attach(row, 0)
    minus, plus = (score.attach(row, s) for s in (-1, 1))
    for key in orbit.RIVALS:
        for i, r in enumerate((minus, plus)):
            assert r["robust"][key] == pytest.approx(
                log(row["rivals"][key]["weight"][i])
            )
    assert minus["fixed"]["total"] * plus["fixed"]["total"] < 0
    # This deliberately damaged frozen probability must fail before scoring.
    row["meter"] += 0.05
    monkeypatch.setattr(
        archive, "answers", lambda *_: pytest.fail("read sign too early")
    )
    with pytest.raises(AssertionError):
        score.panel({"starts": {"L2-1572001": start}})
