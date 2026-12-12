"""Gate tomography, individual finite events and the signed two-contact signals."""

import json

import numpy as np
import pytest

pytest.importorskip(
    "science.gateway_clock.gateway", reason="Requires the Collider checkout"
)
pytestmark = pytest.mark.collider

from science.standing_beam import beam as ldc  # noqa: E402
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway.active.flower.light import (  # noqa: E402
    read as l,
)


def two_counts(g, sender, reader):
    """Obtain the clock and signed current from both exits with a finite pilot."""
    x, p = l.r.m.a.gate.quadrature(96)
    total = np.zeros(2)
    b1 = -6 * l.H
    for j in reader:
        w = 4 * abs(j)

        def observed(y):
            angle = w * (
                np.array([y, y + b1, y - b1])[:, None] / l.K
                + x * np.sqrt(-2 * np.log(l.V))
            )
            blue, db = l.r.m.exits(angle, j, 1)
            red, dr = l.r.m.exits(angle, j, -1)

            def inner(a, b):
                return (a.conj() * b).sum(axis=-1) @ p

            hand = inner(red, blue)[0]
            current = 1j * w * inner(blue, db)
            np.testing.assert_allclose(
                current, 1j * w * inner(red, dr), atol=2e-14, rtol=0
            )
            shift = -6 * l.H * (current[1] - current[2]).real / 2
            return np.array(
                [
                    -(hand * np.exp(-1j * l.H)).imag / (l.D * l.H),
                    w * shift / (6 * l.H * l.K * np.sin(w * b1 / l.K)),
                ]
            )

        for i in sender:
            d = 4 * abs(i) * g
            total += (
                np.sign(i)
                * l.S
                / l.D
                * (observed(0) - (observed(d) + observed(-d)) / 2)
            )
    return total / (len(sender) * len(reader))


def test_clock_and_two_counts():
    for s, b in l.CASES.values():
        for g in (-0.37, 0.0, 2.5):
            np.testing.assert_allclose(
                two_counts(g, s, b), l.measure(g, s, b), atol=2e-14, rtol=0
            )
        tail = np.array([0.2, 0.02, -0.11, 0.05])
        power = tail @ tail
        coef, bound = l.taylor(s, b)
        actual = np.sum(l.measure(tail, s, b), axis=1)
        assert np.all(abs(actual - power * coef) < power**2 * bound)


def test_transposed_aperture():
    # At one receiver address inject the seven ordinary stream components directly.
    points = np.array([[10, 0], [0, 40], [35, -40]])
    _, wt, wa = l.weight(points)
    x, y, _ = ldc.transmit(np.zeros((568, 568)), l.R, l.T)
    source = l.b.plane()
    station = np.stack([x, np.full_like(x, l.R)], axis=1)
    kernel = l.r.tape(station[:, None, :] - points, l.r.P.UNIT, l.T)
    for i, t in enumerate((99, 185, 7)):
        incoming = sum(
            c * source[t, points[i, 1] + l.R + q] for (p, q), c in l.r.FLOWER.items()
        )
        z = np.zeros((l.T + 1, len(x)))
        z[t:] = incoming * kernel[: l.T + 1 - t, :, i]
        direct = ldc.compare((x, y, z), l.R, l.WIDTH)
        np.testing.assert_allclose(
            [wt[t, i], wa[t, i]],
            [direct["delay"], direct["angle"]],
            rtol=1e-9,
            atol=3e-12,
        )
        assert abs(wt[t, i]) > 1e-10


def test_parallel_receiver_and_source():
    record = l.run()
    l.r.check(record, json.loads((l.HERE / "readings.json").read_text()))
    cases = record["records"]
    inv, forward = cases["inverse"], cases["forward_reader"]
    for key in ("launch_clock", "impulse", "elapsed_loss"):
        assert inv[key] == forward[key]
    for key in ("angle", "paired"):
        assert inv[key] == -forward[key]
    assert inv["maximum_chi"] < 0 < forward["minimum_chi"]
    assert inv["angle"] > 0 > inv["endpoint"]
    prior = json.loads((l.r.HERE / "readings.json").read_text())["cases"]["both"]
    np.testing.assert_allclose(
        inv["limit"]["impulse"], prior["axis_motion"], rtol=1e-13
    )
    for d, row in zip(inv["impulse"], prior["records"][:4], strict=True):
        np.testing.assert_allclose(
            d * row["radius"] ** 2, row["sum_through_end"], atol=1e-15
        )
    for case in (forward, cases["same_draw_law"]):
        assert case["minimum_clock"] > 0 and case["minimum_chi"] > 0
        assert case["launch_clock"][1] > case["launch_clock"][0]
        assert max(case["impulse"]) < 0
        assert case["endpoint"] > 0 > case["angle"]
        assert case["limit"]["light_per_clock"] > 130
        alltime = case["all_ages"]
        assert alltime["minimum_clock_lower"] > 0 and alltime["minimum_chi_lower"] > 0
        bound = alltime["cosine_bound"]
        assert max(np.add(alltime["impulse"], bound["impulse"])) < 0
        assert (
            alltime["endpoint"] - bound["endpoint"]
            > 0
            > alltime["angle"] + bound["angle"]
        )
