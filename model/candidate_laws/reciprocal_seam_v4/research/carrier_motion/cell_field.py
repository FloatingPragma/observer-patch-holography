"""A signed material motion read from active electric flux alone after calibration."""

import argparse
import json
from math import pi, sin, sqrt

import numpy as np

from . import axis_bulk as b
from . import axis_tapes as tapes
from . import axis_words as w

EDGES = ((1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (3, 7))
HEIGHT2 = (1 - 2 / sqrt(5)) / 3


def electric(src, s, labels):
    order = [
        s.edges.index((src["holders"][i - 1], src["holders"][j - 1])) for i, j in EDGES
    ]
    flux = np.asarray(s.fluxes, dtype=int)[:, order]
    incidence = np.zeros((7, 6), dtype=int)
    for j, (i, k) in enumerate(EDGES):
        incidence[i - 1, j], incidence[k - 1, j] = 1, -1
    charge = flux @ incidence.T
    charge[:, -1] += 1
    assert np.array_equal(charge, labels == 1)
    cost = np.sum(flux**2, 1)
    layer = 1 + flux @ [-1, 1, -1, 1, -1, -1]
    assert np.array_equal(layer, 1 - cost % 2)
    site = np.argmax(charge, axis=1)
    rows = [np.flatnonzero(site == i)[0] for i in range(7)]
    assert np.array_equal(flux, flux[rows][site])
    for k, (i, j) in enumerate(EDGES):
        assert np.array_equal(
            flux[rows[i - 1]] - flux[rows[j - 1]], np.eye(6, dtype=int)[k]
        )
        assert layer[rows[i - 1]] != layer[rows[j - 1]]
    return flux[rows], cost[rows], layer[rows]


def charts(frame, layer):
    points = np.asarray(frame["points"])
    step = np.asarray(frame["step"])
    normal = step[0] - step[1] - step[3]
    normal /= np.linalg.norm(normal)
    x = points - points[:1]
    z = x @ normal
    np.testing.assert_allclose(z, layer * sqrt(HEIGHT2), rtol=0, atol=1e-13)
    center = (x - z[:, None] * normal) / sqrt(1 - HEIGHT2)

    def d(y):
        return ((y[None] - y[:, None]) ** 2).sum(2)

    full, flat = d(x), d(center)
    dz = layer[None] - layer[:, None]
    np.testing.assert_allclose(
        full, (1 - HEIGHT2) * flat + HEIGHT2 * dz**2, rtol=0, atol=1e-13
    )
    return full, flat, dz


def reports(weights, charts):
    full, flat, dz = charts
    return {
        name: float(np.sum(weights * y))
        for name, y in (
            ("mean_signed_layers", dz),
            ("flip", dz**2),
            ("full", full),
            ("centred", flat),
        )
    }


def make(mounted=False):
    src, s, x, labels = w.apparatus(mounted)
    flux, cost, layer = electric(src, s, labels)
    turns = json.loads(b.INPUT.read_bytes())
    data = json.loads((w.HERE / "axis_charge.json").read_bytes())
    matrix = np.array(data["transfer"])
    charts0 = charts(b.ruler(turns, 0), layer)
    charts1 = charts(b.ruler(turns, 1), layer)
    np.testing.assert_allclose(charts0, charts1, rtol=0, atol=1e-13)
    g = pi / 4
    z = sqrt(g * g + 1 / 216**2)
    q = (g * sin(z) / z) ** 2
    tab = np.eye(7)
    err = 0.0
    stops = []
    for layer_gates, op in zip(src["layers"], tapes.native(), strict=True):
        x = op @ x
        for i, j in layer_gates:
            ix = [i - 1, (j or 7) - 1]
            tab[:, ix] = tab[:, ix] @ np.array([[1 - q, q], [q, 1 - q]])
        for seat, p in zip((labels == 1).T, tab[6], strict=True):
            a = x[seat]
            err = max(err, float(np.max(abs(a.conj().T @ a - p * np.eye(20)))))
        stops.append(
            {"prob": tab[6].tolist(), **reports(np.eye(7)[6, :, None] * tab, charts0)}
        )
    np.testing.assert_allclose(tab, matrix, rtol=0, atol=1e-14)
    assert err < 1e-13
    u = tapes.native_period()
    start = np.linalg.matrix_power(u, 19) @ w.apparatus()[2]
    dz = charts0[-1]
    masks = (labels == 1).T
    electric_price = (np.asarray(s.fluxes, dtype=int) ** 2).sum(1)
    bit = 1 - electric_price % 2
    # Project at write 57. Act with the next three native generators before
    # the second electric measurement. No intermediate query or spatial map.
    signed = np.zeros((20, 20), complex)
    for seat, mask in enumerate(masks):
        y = u[:, mask] @ start[mask]
        signed += y.conj().T @ ((bit - layer[seat])[:, None] * y)
    end = u @ start
    separate = end.conj().T @ (bit[:, None] * end) - start.conj().T @ (
        bit[:, None] * start
    )
    gap = 0.0
    direct = {}
    for name, rho in tapes.launches().items():
        first = np.array(
            [np.trace(start[t].conj().T @ start[t] @ rho).real for t in (labels == 1).T]
        )
        direct[name] = reports(first[:, None] * matrix, charts0)
        observed = float(np.trace(signed @ rho).real)
        assert abs(observed - direct[name]["mean_signed_layers"]) < 1e-13
        direct[name]["change_separate_copies"] = float(np.trace(separate @ rho).real)
        for panel in data["panels"]:
            p = np.array(panel["forecasts"][name]["position_57"])
            gap = max(gap, float(abs(observed - (p[:, None] * matrix * dz).sum())))
    assert gap < 1e-8
    return {
        "source": src,
        "edges": list(map(list, EDGES)),
        "flux": flux.tolist(),
        "price_units": cost.tolist(),
        "upper": layer.tolist(),
        "normal_height2": HEIGHT2,
        "crossing": q,
        "from_seven_per_write": stops,
        "max_native_block_error": err,
        "from_57_to_60": direct,
        "max_signed_layer_forecast_error": gap,
        "sample_allowance_signed_layers": float(
            np.abs((matrix * dz).sum(1)).sum()
            * max(p["max_sample_position_allowance"] for p in data["panels"])
        ),
        "conditionals_57_to_60": [
            reports(np.eye(7)[i, :, None] * tab, charts0) for i in range(7)
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    print(json.dumps(make(parser.parse_args().mounted), indent=1))
