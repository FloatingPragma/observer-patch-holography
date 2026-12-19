"""Finite controls on a real L1 delivery and receipt checks on the L3 summaries."""

from hashlib import sha256
import json
from math import log

import numpy as np
import pytest
from scipy.stats import norm

from .. import records
from ..neutral import extract
from . import audit_flux, clock, flux, pairs
from .delivery import HERE, ROOTS


def test_fields_on_sealed_waits():
    root = HERE.parent / "circulation" / "fresh"
    key = "shuttle/L1-990073/quiet"
    case = json.loads((root / "manifest.json").read_bytes())["cases"][key]
    info, tape, hands, seals = records.receive(root, key, case)
    assert seals == json.loads((root / "receipts.json").read_bytes())[key]
    standard, _ = pairs.measure(info, tape, hands)
    result = flux.measure(info, tape, hands, standard)
    old = clock.compare(standard)
    d = extract.extract(info, tape, pairs.WIDTH)
    settings = audit_flux.build(info, d["contrast"], d["gains"])
    edges, _, levels, _ = settings
    by_charge = {
        g: audit_flux.check(
            g, standard, d["gains"], audit_flux.quadrature(d["rates"][:-1]), *settings
        )
        for g in flux.GROUPS.values()
    }
    flux.check(result, by_charge)
    # Calculate the actual opening contrast directly on each repeated incidence.
    y = (tape["lo"] + tape["hi"]) / 2
    observed = 0.0
    for i, f, t in zip(standard["i"], standard["first"], standard["t"], strict=True):
        for edge in edges[i]:
            v = levels[f - 1 : t, edge] - levels[f - 1, edge]
            observed += v @ (y[f - 1 : t, edge] - y[f - 1, edge])
    assert result["meters"]["all"]["opening"]["estimate"] == pytest.approx(
        observed, abs=1e-10
    )
    for group in flux.GROUPS:
        for name in ("n", "plus", "expected", "tail", "waits"):
            assert result["clock"][group][name] == pytest.approx(
                old[group][name], abs=1e-11
            )

    # A constant opening offset and different loop values may not steer the
    # new probabilities. This changes only the reader's arguments.
    shifted = {
        **tape,
        "lo": tape["lo"] + 8,
        "hi": tape["hi"] + 8,
        "rate": np.zeros_like(tape["rate"]),
    }
    new, _ = pairs.forecasts(info, tape, flux={})
    test, _ = pairs.forecasts(info, shifted, flux={})
    for field in ("p", "exposure", "grid"):
        np.testing.assert_allclose(new[field], test[field], atol=1e-10, rtol=0)
    assert np.any(abs(new["exposure"] - standard["exposure"]) > 1e-3)


def test_repeated_endpoint_errors_and_gain_guard():
    # Same address, two records of the same one-unit difference.
    d = dict(
        t=np.array([2, 2]),
        first=np.ones(2, int),
        i=np.array([0, 1]),
        exposure=np.full(2, 0.25),
    )
    ctx = dict(
        levels=np.array([[0.0, 0.0, 0.0, 0.0, 0.0], [1.0, 0.0, 0.0, 0.0, 0.0]]),
        sides=np.array([[0, 1, 2], [0, 3, 4]]),
        gains=np.zeros((2, 5)),
    )
    Y = ctx["levels"] + np.arange(5)
    loops = np.array([[1.0], [0.0]])
    B = np.array([[-1.0], [0.0], [0.0], [0.0], [0.0]])

    def panel():
        return flux.panel(d, np.ones(2, bool), ctx, Y, loops, B)

    result = panel()
    assert (
        result["expected"]
        == result["opening"]["estimate"]
        == result["loop"]["estimate"]
        == 2
    )
    assert result["opening"]["se"] ** 2 == pytest.approx(24)
    assert result["loop"]["se"] ** 2 == pytest.approx(4 * 39 / 25)
    ctx["gains"][1, 0] = 1
    assert panel() == result
    ctx["gains"][0, 0] = 1
    with pytest.raises(AssertionError):
        panel()


def test_receipts_and_aggregation():
    row = json.loads((HERE / "flux.json").read_bytes())
    assert row["plan"] == sha256((HERE / "FLUX_PLAN.md").read_bytes()).hexdigest()
    assert row["records"] == sha256((HERE / "records.json").read_bytes()).hexdigest()
    assert row["multipliers"] == [1, 0.5, 0.25, -0.5, -1]
    assert row["point"] == pytest.approx(log(24000))
    assert row["continuous"] == pytest.approx(log(2400))
    assert norm.sf(row["meter"]) * 2 * 48 == pytest.approx(0.01)
    assert tuple(row["histories"]) == ROOTS
    pins = json.loads((HERE / "records.json").read_bytes())["histories"]
    baseline = json.loads((HERE / "clock.json").read_bytes())["histories"]
    for seed, h in row["histories"].items():
        assert h["manifest"] == pins[seed]["manifest"]
        assert h["perturbation"] < 1e-9
        meters = h["meters"]
        clocks = h["clock"]
        names = ("single", "positive", "negative")
        for group, panel in meters.items():
            assert panel["turns"] == clocks[group]["waits"]
            assert panel["intervals"] == clocks[group]["n"]
            assert panel["expected"] > 0 and 0 < panel["max_exposure"] < 1
            for k in ("plus", "expected", "n", "waits"):
                assert clocks[group][k] == pytest.approx(
                    baseline[seed][group][k], abs=1e-9
                )
            for k in ("opening", "loop"):
                meter = panel[k]
                lo, hi = meter["interval"]
                assert (lo + hi) / 2 == pytest.approx(meter["estimate"])
                assert (hi - lo) / 2 == pytest.approx(row["meter"] * meter["se"])
                assert meter["squared_floor"] == pytest.approx(
                    max(0.0, lo, -hi) ** 2 / panel["expected"]
                )
        for key in ("expected", "turns", "intervals"):
            assert meters["all"][key] == pytest.approx(
                sum(meters[g][key] for g in names)
            )
        for key in ("opening", "loop"):
            assert meters["all"][key]["estimate"] == pytest.approx(
                sum(meters[g][key]["estimate"] for g in names)
            )
        np.testing.assert_allclose(
            np.sum([clocks[g]["log_ratio"] for g in names], axis=0),
            clocks["all"]["log_ratio"],
            rtol=0,
            atol=1e-9,
        )
