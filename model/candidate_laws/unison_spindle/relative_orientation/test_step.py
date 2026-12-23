"""Exercise the forecast on exact controls and a native settlement."""

from math import factorial
import numpy as np
from scipy.stats import ncx2

from . import independent, orientation, step


def test_native_recalculation():
    pair = next(p for p in orientation.measure.archives() if p[0] == "L2-9093")
    result = orientation.evaluate([pair], 1)
    independent.check(result, independent.calculate([pair]))
    measurements = step.measure_step([pair])
    assert measurements["used"] == 1
    assert measurements["worst"] < 1e-10
    assert all(
        block["native"]
        for w in ("2", "3")
        for block in measurements[w]["groups"].values()
    )


def test_power_and_slope():
    key, info, tape, signs, _ = next(
        orientation.measure.matched(orientation.measure.archives())
    )
    mesh = step.reader.layout(info)
    opening = tape["lo"][0] - tape["hi"][0]
    u = step.reader.pulses(step.ports.H[mesh.port], opening / np.sqrt(12))
    _, g = step.reader.loops_and_gradient(mesh, u)
    full = step.reader.replay(info, tape, signs, stop=2)["loop"][1]
    direct = step.direct(info, mesh.port, opening)
    for col, b in enumerate((slice(3), slice(3, 5))):
        v, f = u[:, b, b], g[:, b, b]
        before, after = step.curve(mesh, v, f, np.array([-1.0e-6, 1.0e-6]))
        np.testing.assert_array_equal(after >= before, step.group_by_slope(mesh, v, f))
        # The full source-driven prediction differs by an unknown phase only.
        np.testing.assert_allclose(
            full[:, 2 * col] ** 2 + full[:, 2 * col + 1] ** 2,
            direct[3, :, col],
            atol=1.0e-10,
        )


def test_inversion_and_envelope():
    lo, hi = step.limits(150, 1500.0)
    np.testing.assert_allclose(
        [ncx2.cdf(500, 300, z * 50) for z in (lo, hi)], [0.9995, 0.0005], atol=1.0e-10
    )
    assert step.limits(100, 0.0) == (0.0, -1.0)
    assert 18 * 7.2**48 / factorial(48) < 1e-17
    np.testing.assert_allclose(
        step.intervals(np.ones(step.CELLS, dtype=bool)), [[-0.5, 0.5]]
    )
    assert step.intervals(np.zeros(step.CELLS, dtype=bool)) == []
