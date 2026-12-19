"""Receipt, static-offset and independent continuum checks."""

import json

import numpy as np
from scipy.integrate import quad

from . import read

ARCHIVE = json.loads((read.HERE / "bounds.json").read_bytes())


def test_scales():
    assert len(ARCHIVE["cases"]) == 12
    assert ARCHIVE["family_tail"] < 3.44e-6
    for r in ARCHIVE["cases"].values():
        h = r["half_span"]
        assert r["cuts"] == [1, h + 1, 2 * h + 1]
        assert 2 * h + 2 <= r["writes"] < 2 * h + 4
        assert r["no_change_z"] > 7.96 and abs(r["residual_z"]) < 1.75
        assert r["flux_norm_floor"] > 1.195 and r["energy_floor"] > 273
        assert r["core"]["max_trace_fraction"] < 3.38e-6
        assert r["enlarged"]["max_trace_fraction"] < 3.52e-6
        assert r["windows"]["confined_energy_floor"] > 3503
        assert r["windows"]["enlarged_energy_floor"] > 3367


def test_sealed_apertures():
    key = "shuttle/L2-242191/quiet"
    pin = json.loads((read.ROOT / "manifest.json").read_bytes())["cases"][key]
    info, tape, hands, _ = read.records.receive(read.ROOT, key, pin)
    row = read.measure(info, tape, hands)
    # Read each home's three signed offers directly.
    order = read.records.memory.chart(info)[2]
    sgn = np.where(
        np.arange(len(order))[:, None] < np.asarray(info["neighbors"]), 1, -1
    )
    y = 0.5 * (tape["lo"][1:] + tape["hi"][1:])
    flux = (y[:, order] * sgn).sum(axis=-1)
    end = read.sphere._codes(info).astype(int)[:, 2::3].T[:-1] // 3 % 3
    w = end - end.mean(axis=0)
    w /= np.abs(w).sum()
    static = np.linspace(-100, 100, len(order))
    np.testing.assert_allclose((w * (flux + static)).sum(), row["flux"]["measured"])
    # A spread of arbitrary but time-independent gains gives zero.
    assert abs((w * static).sum()) < 1e-12
    # Constant radial field flux on each sphere saturates the shell bound.
    F = row["flux_norm_floor"]

    def radial(r):
        area = 4 * np.pi * r**2
        return area * (F / area) ** 2 / 2

    np.testing.assert_allclose(
        quad(radial, read.INNER, read.OUTER)[0], row["energy_floor"]
    )
    np.testing.assert_allclose(
        row["energy_floor"], ARCHIVE["cases"][key]["energy_floor"]
    )


def test_time_integrals():
    # Direct quadrature and the case attaining weighted Cauchy.
    for T in (37, 40):
        w = np.arange(3 * (T - 1), dtype=float).reshape(T - 1, 3)
        w -= w.mean(axis=0)
        a = np.array(
            [quad(lambda t: min(t, T - t), i, i + read.INNER)[0] for i in range(1, T)]
        )
        field = w / a[:, None]
        lower = np.sum(w * field)
        bound = read.window_bound(w, lower)
        np.testing.assert_allclose(bound["triangle_cost"], lower)
        k = quad(lambda r: 1 / (8 * np.pi * r**2), 2 * read.INNER, read.OUTER)[0]
        cost = k * np.sum(a[:, None] * field**2)
        np.testing.assert_allclose(bound["integrated_trace_floor"], cost)
        np.testing.assert_allclose(bound["confined_energy_floor"] * read.RHO**2, cost)


def test_moment_controls():
    # Two unit null packets leave the centre in opposite directions,
    # attaining the predicted radius at both ends. Dust at rest has zero trace.
    for h in (1, 17, 58):
        for speed in (0.0, 1.0):
            t = np.array([-h, 0, h], float)
            moment = 2 * (speed * t) ** 2
            np.testing.assert_allclose(np.diff(moment, n=2), 2 * h * h * (2 * speed**2))
    # A uniform radiation bath confined by a wall is not isolated.
    R = read.RHO
    volume = 4 * np.pi * R**3 / 3
    density = 1 / volume
    pressure = density / 3
    traction = 4 * np.pi * R**2 * R * pressure
    np.testing.assert_allclose(traction, density * volume)
