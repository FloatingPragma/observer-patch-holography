"""Clock and transport separation on two independently read hands."""

import json
from math import pi
import numpy as np
import pytest

from .. import predict
from ...unison_spindle import law as spindle
from . import clocks, clock_read as read, native_read, test_routes


def test_readings_on_both_hands():
    result = read.report()
    test_routes.close(
        result, json.loads((clocks.HERE / "clock_read.json").read_bytes())
    )
    for block in ("calibrated", "allowance"):
        rows = result[block]["routes"]
        for name, (returning, reference) in rows.items():
            for sensor in (returning, reference):
                assert sensor["timing_agrees"] and sensor["field_agrees"]
            assert returning["native_overlap"] and returning["work_overlap"]
            assert (
                returning["work"][0] > 0
                if name == "short"
                else returning["work"][1] < 0
            )
            assert reference["level"][0] <= 0 <= reference["level"][1]
        assert rows["long"][0]["level"][0] > 0.92
        assert max(np.abs(result[block]["extra_ticks"]["6"])) < 0.024
    assert result["settlements"] == 144


def responses(theta, level):
    # Exponentiate the spectrum directly, using a different decomposition.
    w, v = np.linalg.eigh(spindle.G)
    hand = (v * np.exp(-1j * w * theta)) @ v.conj().T @ predict.native(0)
    hand *= np.exp(1j * level * np.array([1 / 9] * 3 + [-1 / 6] * 2))
    return np.array([abs(np.vdot(x, hand)) ** 2 for x in clocks.RAYS]), hand


def test_independent_rays_and_limits():
    for theta, level in ((pi / 6, 0.0), (pi / 6, 1.0), (pi / 3, 0.0), (0.4, -0.25)):
        p, hand = responses(theta, level)
        out = read.decode(np.column_stack([p - 1e-9, p + 1e-9]), 0.0)
        for k, x in (
            ("theta", theta),
            ("level", level),
            ("even", abs(np.vdot(predict.native(6), hand)) ** 2),
            ("odd", abs(np.vdot(predict.native(13), hand)) ** 2),
        ):
            assert out[k][0] <= x <= out[k][1]
    bad = np.column_stack([p, p])
    bad[0] = [0.0, 0.0]
    with pytest.raises(ValueError):
        read.decode(bad, 0.0)
    with pytest.raises(ValueError):
        read.decode(bad[:3], 0.0)


def test_free_turn_and_transport_alias():
    a, _ = responses(pi / 6, 1)
    alias, _ = responses(pi / 6 + 2 * pi, 1 - 18 / 5 * read.R * 2 * pi)
    np.testing.assert_allclose(a, alias, rtol=0, atol=1e-12)
    only_time, _ = responses(pi / 6 + 5 / (18 * read.R), 0)
    np.testing.assert_allclose(a[2:], only_time[2:], rtol=0, atol=1e-12)
    assert np.linalg.norm(a[:2] - only_time[:2]) > 0.02


def test_new_native_predictions():
    result = native_read.report()
    test_routes.close(
        result, json.loads((clocks.HERE / "native_read.json").read_bytes())
    )
    assert result["settlements"] == 676
    for route in result["routes"].values():
        for row in route:
            assert row["overlap"]
            assert row["n"] == 320


def test_zero_field_windings_without_the_recorded_clock():
    from decimal import Decimal, localcontext

    frozen = json.loads((clocks.HERE / "clock_read.json").read_bytes())
    native = json.loads((clocks.HERE / "native_read.json").read_bytes())
    intervals = np.array(
        frozen["brackets"]["long"][0] + [native["routes"]["long"][0]["threshold"]]
    )
    for extra, eps in ((316405, 0.0), (191, 0.001)):
        with localcontext() as ctx:
            ctx.prec = 50
            cycles = (
                (Decimal(3) + Decimal(5).sqrt())
                / 2
                * (Decimal(extra) + Decimal(1) / 12)
            )
            phi = float(cycles % 1) * 2 * pi
        x = (
            read.ALPHA * clocks.axis
            + clocks.tan * np.exp(-1j * pi / 6)
            + np.eye(5)[3] * np.exp(-1j * phi)
        ) / np.sqrt(2)
        p = np.array(
            [abs(np.vdot(r, x)) ** 2 for r in [*clocks.RAYS, predict.native(6)]]
        )
        assert np.all(intervals[:, 0] - eps < p)
        assert np.all(p < intervals[:, 1] + eps)


def test_independent_uniform_audit():
    # Implementation audit only. The prediction and score never read these draws.
    # At 6 and 13 the hands have no joint neighbours. Use the clock spectrum
    # and delivered route class, independent of the simulator's sign sampler.
    with np.load(clocks.HERE / "native.npz", allow_pickle=False) as data:
        for route, f in (("short", 0), ("long", 1)):
            _, x = responses(pi / 6, f)
            _, y = responses(pi / 3, 0)
            p = np.array(
                [
                    abs(np.vdot(predict.native(6), x)) ** 2,
                    abs(np.vdot(predict.native(13), y)) ** 2,
                ]
            )
            for k in range(320):
                draws = np.random.default_rng([202612671, f, k]).random(4)[[0, 2]]
                h = data[f"{route}-{k}_hand"]
                np.testing.assert_array_equal(h[1, [6, 13]], np.where(draws < p, 1, -1))
