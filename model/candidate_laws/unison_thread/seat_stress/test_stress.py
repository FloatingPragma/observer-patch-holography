"""Check each registered contrast and the independent meter-noise projection."""

from math import log, sqrt
import json

import numpy as np
import pytest

from . import cross, flow, innovation, matched, settle
from ..reader import arrangements
from .forecast import circuits

pytestmark = pytest.mark.usefixtures("archive_arithmetic")


def compare(actual, saved):
    if isinstance(saved, dict):
        assert actual.keys() == saved.keys()
        for key in saved:
            compare(actual[key], saved[key])
    elif isinstance(saved, list):
        for a, b in zip(actual, saved, strict=True):
            compare(a, b)
    elif isinstance(saved, float):
        np.testing.assert_allclose(actual, saved, atol=1e-11, rtol=0)
    else:
        assert actual == saved


def load(name):
    return json.loads((settle.HERE / (name + ".json")).read_bytes())


def test_contact_and_separate_meters():
    data = matched.panel()
    compare(data, load("matched"))
    v, w = data["budget"]["measured_wilson"]
    assert v > 0.004 and w > 0.017
    assert data["budget"]["scale_free_floor"] > 0.018
    assert data["budget"]["highest_loop_error"] < 1e-9
    assert data["budget"]["changed_rings"] == [30, 64, 66, 151]
    assert not any(data["phase_spread"].values())
    for home, ranks in zip(("109", "110"), ((1, 1), (3, 2)), strict=True):
        p = data["receivers"][home]
        assert (p["raw_rank"], p["corrected_rank"]) == ranks
        assert max(p["error"], p["closing_error"]) < 1e-9
        assert min(p["no_loop"], p["reversed_loop"]) > 0.03
    assert data["receivers"]["110"]["no_gain"] > 0.99
    rows = data["geometry"]["rows"]
    assert all(np.diff([p["raw_volume"] for p in rows]) < 0)
    assert all(np.diff([p["corrected_area"] for p in rows]) < 0)
    assert all(np.diff([p["allowance"] for p in rows]) > 0)


def test_delayed_interaction():
    data = cross.report()
    compare(data, load("cross"))
    assert [r["eligible"] for r in data["rows"]] == [False] + [True] * 5
    for row in data["rows"][1:]:
        p = row["result"]
        assert min(row["matched"].values()) == 8
        assert p["resolved"] and min(p["reverse_error"], p["additive_error"]) > 1e-9
        assert (
            max(p[k] for k in ("cost_error", "trace_error", "other_contact", "outside"))
            < 1e-10
        )
        assert abs(p["odd_predicts_exchange"] - p["measured"]["exchange"]) < 1e-10
        for k in ("closing", "opening"):
            assert max(abs(v) for v in p[k].values()) < 1e-10


def test_local_energy_and_quadrature():
    rows = flow.report()
    compare(rows, load("flow"))
    for r in rows:
        p = r["balanced"]
        assert (
            max(
                p[k]
                for k in (
                    "max_edge_error",
                    "order_error",
                    "max_ring_error",
                    "max_electric_error",
                )
            )
            < 1e-9
        )
        for k in ("work_model", "work_closing", "work_opening"):
            np.testing.assert_allclose(p[k], [0, 1 / 12], rtol=0, atol=1e-9)
        np.testing.assert_allclose(
            np.subtract(p["corrected"], p["remainder"]),
            p["work_model"],
            atol=1e-9,
            rtol=0,
        )
        assert abs(p["entropy_per_work"] - 24 * log(2)) < 1e-9
        if r["d"]:
            mixed = r["mixed"]
            assert (
                max(
                    abs(mixed[k])
                    for k in (
                        "work",
                        "measured_work",
                        "max_ring_residual",
                        "error_outside_151",
                        "balance_residual",
                    )
                )
                < 1e-9
            )
    assert abs(rows[1]["mixed"]["predicted_error"]) > 2e-7


def test_innovation_independent_noise_and_contrast():
    saved = load("innovation")
    for key, head, tape in innovation.records():
        stats = innovation.score(head, tape)
        compare(stats, saved[key])
        mesh, _, _, a, b, x = arrangements(head, tape["lab"])
        _, c = circuits(mesh)
        t = len(a)
        # Recover instrument draws only for an independent provenance audit.
        rng = np.random.default_rng(int(key))
        rng.integers(7, size=320)
        rng.permutation(320)
        errors = rng.normal(size=(t, 2088))
        open_err = sqrt(6) * (errors[:, :480] + errors[:, 480:960]) / 2
        final_err = sqrt(3) * errors[-1, -480:]
        trace_err = sqrt(3) * errors[:, 960:1608].reshape(t, 162, 4)
        by_meter = innovation.meter(
            c, (tape["lo"] + tape["hi"]) / 2, tape["close"][-1], tape["rate"]
        )
        noise = innovation.meter(c, open_err, final_err, trace_err)
        np.testing.assert_allclose(by_meter - noise, x - a, atol=1e-10, rtol=0)
        for start, part in enumerate([stats, stats["after_initialization"]]):
            r = (x - (a + b) / 2)[start:]
            m = float((r * noise[start:]).sum())
            assert abs((part["measured_cost"] - part["expected_cost"]) * 12 - m) < 1e-9
            assert part["pass_both"]
            # Equivalent variance computed from the covariance of the differences.
            o = 2 * np.sum(r * r) - 2 * np.sum(r[1:] * r[:-1])
            rate = 0.0
            for ring in c:
                oriented = r[:, ring != 0] @ ring[ring != 0]
                rate += (6 / abs(ring).sum()) ** 2 * np.sum(oriented**2)
            assert abs(sum(part["meter_variances"]) - 3 * (o + rate * 13 / 225)) < 1e-7
            assert (
                abs(part["surprisal_nats"] - 48 * log(2) * part["expected_cost"]) < 1e-9
            )
            # A deterministic lower winner also has the fair squared residual.
            forced = np.ceil((a + b) / 2) - (a + b) / 2
            np.testing.assert_array_equal(forced[start:] ** 2, r**2)
