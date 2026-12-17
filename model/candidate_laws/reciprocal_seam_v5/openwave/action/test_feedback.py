"""Independent checks on the charge feedback and on the endpoint-only inverse."""

import json
from cmath import exp
from functools import cache

import numpy as np
import pytest
from flint import acb, arb, ctx
from scipy.linalg import expm

from . import feedback as f

report = cache(f.report)


def test_late_endpoints_and_charge_control():
    saved = json.loads(f.OUT.read_text())
    replay = report()
    assert (
        replay["homes"]
        == saved["homes"]
        == [1597151118, 1597151113, 1597151115, 1597151114]
    )
    assert replay["manifest"] == saved["manifest"]
    g, chi = replay["g_chi"]
    np.testing.assert_allclose([g, chi], saved["g_chi"], rtol=0, atol=1e-12)
    for name, q in (("charged", 4), ("equal_charge", 0)):
        data = replay[name]
        for key, values in data.items():
            if key.endswith("phase"):
                # The reference is exactly at the principal argument cut.
                values = np.exp(1j * np.array(values))
                ref = np.exp(1j * np.array(saved[name][key]))
            else:
                ref = saved[name][key]
            np.testing.assert_allclose(values, ref, rtol=0, atol=1e-12)
        kernel, offset = f.infer(data["calibration"])
        assert abs(offset - 1) < 1e-12
        np.testing.assert_allclose(
            kernel, f.forecast(g, q * q * chi), rtol=0, atol=1e-12
        )
        assert abs(abs(kernel[0]) ** 2 + abs(kernel[1]) - 1) < 1e-12
        np.testing.assert_allclose(
            data["observed"], data["prediction"], rtol=0, atol=1e-12
        )
        for tone in f.TONES:
            assert abs(abs(f.connected(kernel, tone)) - 1) < 1e-12
    charged = replay["charged"]
    assert (
        min(
            abs(x - y)
            for x, y in zip(charged["active_only"], charged["observed"], strict=True)
        )
        > 0.015
    )
    assert (
        min(
            abs(x - y)
            for x, y in zip(
                charged["observed"], replay["equal_charge"]["observed"], strict=True
            )
        )
        > 0.052
    )


def test_unknown_rotation_and_mark():
    d = exp(0.3j)
    rates = [[f.endpoint(5, n, z * d) for z in f.PHASES] for n in range(3)]
    kernel, offset = f.infer(rates)
    assert abs(offset - d) < 1e-12
    np.testing.assert_allclose(
        kernel, f.infer(report()["charged"]["calibration"])[0], rtol=0, atol=1e-12
    )
    for z in f.TONES:
        direct = (
            sum(
                f.endpoint(5, n, -1j * d * z**n) - f.endpoint(5, n, 1j * d * z**n)
                for n in f.LATE
            )
            / 4
        )
        assert abs(direct - f.late(kernel, z, offset)) < 1e-12
    copied = [[f.endpoint(5, n, z, copy=True) for z in f.PHASES] for n in range(3)]
    assert all(abs(f.fringe(row)) < 1e-12 for row in copied)
    with pytest.raises(ValueError, match="phase reference"):
        f.infer(copied)


def test_direct_block_and_wait_removal():
    edges = ((1, 2), (2, 3), (0, 1))
    sector = f.dynamics.Sector(edges, {0: 5, 1: 1, 2: 5, 3: 1}, (0, -2, -2))
    assert sector.layers == ((0,), (1, 2))
    assert (
        sorted(sum(x * x for x in flux) for flux in sector.fluxes) == [8] * 4 + [24] * 2
    )
    for omit in (False, True):
        centre, wings = [sector._generator(layer) for layer in sector.layers]
        if omit:
            wings -= np.diag([v[0] ** 2 / 108 for v in sector.fluxes])
        u = expm(-1j * wings) @ expm(-1j * centre)
        k = f.forecast(np.pi / 4, 16 / 108, wait=not omit)
        target = sector.words.index((5, 1, 1, 5))
        for index, launch in enumerate((0, target)):
            for count, prediction in enumerate(f.transfer(k, index), 1):
                actual = np.linalg.matrix_power(u, count)[target, launch]
                assert abs(actual - exp(-1j * count * 16 / 108) * prediction) < 2e-12


def test_input_precision_and_idle_price():
    with ctx.workprec(128):
        for key in ("charged", "equal_charge"):
            data = json.loads(f.OUT.read_text())[key]
            inputs = [[acb(arb(x, "1e-6")) for x in row] for row in data["calibration"]]
            kernel, offset = f.infer(inputs)
            a, m, c = kernel
            assert abs(-c.arg() - data["peak"]) < arb(".00012")
            for j, z in enumerate(f.TONES):
                assert abs(f.late(kernel, z, offset) - data["observed"][j]) + arb(
                    "2e-6"
                ) < arb(".0013")
                unit = acb(0, data["phase"][j]).exp()
                assert abs((f.connected(kernel, z) / unit).arg()) < arb(".0012")
            if key == "charged":
                g = arb.pi() / 4

                def phi(d, g=g):
                    y = arb(d) / 2
                    w = (g * g + y * y).sqrt()
                    return (y * w.tan() / w).atan() - y

                assert phi(".148") < a.arg() + g < phi(".1483")
                assert arb(".2962") < -(-1j * m).arg() < arb(".2964")
