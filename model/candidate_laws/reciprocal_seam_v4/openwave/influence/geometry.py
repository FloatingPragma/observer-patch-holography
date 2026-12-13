"""Two charge-return links infer three face coefficients and predict a new load on a third."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ....reciprocal_seam.electric import swap_term
from ...research.free_records.box import cli
from ...research.observer_clock.action import source
from ...source import check_chart
from .meter import collider, price, amplitudes, overlaps, banks, fringe
from .predict import infer


def area(g, chi):
    k = g[:2, 2:4].imag / (9 * chi)
    shared = -float(k[0, 1])
    weights = np.array([shared, k[0, 0] - shared, k[1, 1] - shared])
    assert min(weights) > 0 and abs(k[0, 1] - k[1, 0]) < 1e-11
    return weights


def forecasts(w, chi):
    # Rows A, B, D and R on faces 0, 7 and 8. R also borders a fourth
    # face which does not enter these columns.
    c = np.array([[1, -1, 0], [-1, 0, 1], [0, 1, -1], [1, 0, 0]])
    k = (c * w) @ c[:3].T
    delta = -k * np.array([3, 3, 4])
    return delta, float(16 * chi * k[2, 2])


def read(mounted=False):
    meta = check_chart(mounted)
    src = Path(__file__).with_name("meter.json").read_bytes()
    r = json.loads(src)
    assert r["setup"] == meta
    g, chi = infer(r["blank"], r["pairs"], r["baseline"], r["calibration"]["active"])
    w = area(g, chi)
    change, work = forecasts(w, chi)
    # Only now unseal the supplied chart weights and run the third return.
    chart = source.sphere_chart(
        f"level1-seed{source.SEED}", "registered", *source.archive(1)
    )
    s = chart.index[(10, 36)]
    h = float(source.STEP)
    assert {f: int(sign) for f, sign in chart.sides[s]} == {7: 1, 8: -1}
    actual = np.array([float(chart.areas[f]) for f in [0, 7, 8]])
    np.testing.assert_allclose(h**2 / w, actual, rtol=0, atol=2e-12)
    step, rows, _, d = collider(include_third=True)
    # The three outward signed rows sum to the gradient at 10.
    cols = np.array([rows[0], rows[1], d, rows[2]])
    q = np.array([swap_term(5, t).flux for t in (4, 0, 1)], float)
    assert list(q) == [3, 3, 4]
    direct = []
    for j, inc in enumerate(q):
        e = cols[j] * inc
        b = np.zeros(len(step.area))
        step.step(e, b)
        e -= cols[j] * inc
        direct.append(cols @ e)
    np.testing.assert_allclose(change, np.array(direct).T, atol=1e-12, rtol=0)
    assert abs(price(step, e, b) - work) < 1e-13
    # Detector for shifted one-step commands on D. The delays match.
    x, y = e.copy(), b.copy()
    step.step(x, y)
    a, z = amplitudes(step, [(x, y), (e, b)])
    triangle = [
        banks(overlaps(0 * a, a)),
        banks(overlaps(0 * z, z)),
        banks(overlaps(a, z)),
    ]
    measured = float(
        np.angle(
            fringe(triangle[2])
            / (fringe(triangle[0]).conjugate() * fringe(triangle[1]))
        )
    )
    assert abs(measured - work) < 1e-13
    # Two separate A and B prices alone leave w7+w8 ambiguous.
    rival = w + np.array([0.01, -0.01, -0.01])
    alt, other = forecasts(rival, chi)
    np.testing.assert_allclose(
        np.diag(alt)[:2], np.diag(change)[:2], rtol=0, atol=1e-13
    )
    assert abs(work - other) > 0.0029
    return dict(
        level1=meta["manifest_sha256"],
        source_sha256=sha256(src).hexdigest(),
        faces=[0, 7, 8],
        weights=w.tolist(),
        inferred_areas=(h * h / w).tolist(),
        held=actual.tolist(),
        readings=["10-11", "10-13", "10-36", "0-3"],
        changes=change.tolist(),
        arms=triangle,
        price=work,
        measured_price=measured,
        rival_weights=rival.tolist(),
        rival_price=other,
    )


if __name__ == "__main__":
    cli(read, __file__)
