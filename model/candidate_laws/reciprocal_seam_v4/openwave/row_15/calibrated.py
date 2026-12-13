"""Predict a held-reference overlap of the signed ten from two local comparisons."""

import numpy as np

from ..row_13 import escape as e
from ..threshold_readout import rank_price as r

STOPS = (0, 4, 8, 12, 48, 52, 56)
ERROR = "1e-8"


def fit(rates, error="0"):
    (ga, a), (gc, c) = [r.decode(z, error) for z in rates]
    return dict(g=(ga + gc) / 2, chi=(a - c) / 24, offset=(2 * a + c) / 3)


def training(start, data, cost, layer, gates):
    # Resolve L,C at launch, without resolving which colour is there.
    w, _, _, cuts = data
    left = (w[:, 4] == 5) & (w[:, 5] == 1)
    swap = e.m.release.block(4, e.m.RATE, *data)[2]
    rows = []
    for k in (0, 2):
        y = start[:, :, k : k + 1] * left[:, None, None]
        norm = np.linalg.norm(y)
        field = np.unique(cuts[np.nonzero(y)[0], 4]).item()
        y *= np.exp(-1j * cost / 108)[:, None, None] / norm
        for edge in layer:
            gates[edge](y)
        p = float(np.linalg.norm(y[~left]) ** 2)
        odd = float(np.linalg.norm(y - y[swap]) ** 2 / 4)
        rows.append(dict(cut=field, selected=float(norm**2), rates=[p, odd]))
    assert [x["cut"] for x in rows] == [-1, -4]
    return rows


def reference(x, w, cuts, cost, d):
    mask = (cost == 12) & (cuts[:, 5] == 0) & (w[:, 5] == 1) & (w[:, 6] == 1)
    assert mask.sum() == 24 and ((w[mask, :5] == 1).sum(1) == 2).all()
    z = x[mask]
    z = z - (z @ d)[:, None] * d
    norm = np.linalg.norm(z)
    assert abs(norm - 2 / 9) < 1e-14
    return mask, z / norm


def contact(k, data, cost, swaps, g, chi):
    # Analytic two-word rotation. Each input already carries its electric phase.
    w, stride, codes, _ = data
    q = w[:, k + 1] - w[:, k]
    i = np.flatnonzero(q)
    j = codes.searchsorted(codes[i] + q[i] * (stride[k] - stride[k + 1]))
    delta = chi * (cost[j] - cost[i]) / 2
    freq = np.hypot(g, delta)
    s = np.sin(freq) / freq
    a = np.exp(-1j * (g + delta)) * (np.cos(freq) + 1j * delta * s)
    b = np.exp(-1j * (g - delta)) * (1j * g * s)
    cc = (w[:, k] == 1) & (w[:, k + 1] == 1)
    rank = (w[:, :k] == 1).sum(1)
    turns = []
    for n, swap in enumerate(swaps):
        rows = np.flatnonzero(cc & (rank == n))
        if rows.size:
            turns.append((rows, (1 - np.exp(-2j * g)) * (swap - np.eye(5)) / 2))

    def apply(x):
        x[i] = a[:, None] * x[i] + b[:, None] * x[j]
        for rows, change in turns:
            x[rows] += x[rows] @ change.T

    return apply


def predict(x, data, cost, layers, swaps, mask, ref, g, chi):
    gates = [contact(k, data, cost, swaps, g, chi) for k in range(11)]
    relative = np.exp(-1j * chi * (cost - 12))[:, None]
    odd = (ref - ref @ swaps[2].T) / 2
    y = x.copy()
    out = []
    for t in range(STOPS[-1] + 1):
        if t in STOPS:
            held = ref + (np.exp(-2j * t * g) - 1) * odd
            out.append(np.vdot(held, y[mask]))
        if t < STOPS[-1]:
            y *= relative
            for edge in layers[t % 4]:
                gates[edge](y)
    return np.array(out)


def observed(x, gates, layers, cost, mask, ref):
    # Propagate both arms by the registered blocks, retaining all outcomes.
    free = x.copy()[:, :, None]
    held = np.zeros_like(free)
    held[mask, :, 0] = ref
    phase = np.exp(-1j * cost / 108)[:, None, None]
    out = []
    for t in range(STOPS[-1] + 1):
        if t in STOPS:
            out.append(np.vdot(held, free))
            assert abs(np.linalg.norm(free) - 1) < 1e-12
        if t < STOPS[-1]:
            free *= phase
            for edge in layers[t % 4]:
                gates[edge](free)
            held *= phase
            gates[5](held)
    return np.array(out)


def ports(z):
    return ((1 + np.column_stack([z.real, z.imag])) / 2).tolist()


def read(mounted=False):
    chart = e.m.route(12, mounted)
    source = e.m.source(mounted)[0]
    layers = chart["layers"]
    assert layers == [[8, 4, 0], [9, 3, 7, 1], [6, 10, 2], [5]]
    data, spaces, ids = e.m.sector(12)
    start, cost, _, _ = e.setup(data, spaces, ids)
    assert cost.max() == 244
    swaps, d = e.projection()
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in swaps]
    gates = [e.m.gate(k, data, turns) for k in range(11)]
    calibration = training(start, data, cost, layers[0], gates)
    rates = [item["rates"] for item in calibration]
    estimates = {k: float(v.mid) for k, v in fit(rates).items()}
    x = start[:, :, 0]
    mask, ref = reference(x, data[0], data[3], cost, d)
    args = (x, data, cost, layers, swaps, mask, ref, estimates["g"])
    expected = predict(*args, estimates["chi"])
    control = predict(*args, 0.0)
    direct = observed(x, gates, layers, cost, mask, ref)
    np.testing.assert_allclose(expected, direct, rtol=0, atol=1e-12)
    return dict(
        release=source["release"],
        manifest_sha256=source["manifest_sha256"],
        **chart,
        calibration=calibration,
        estimated=estimates,
        error=float(ERROR),
        intervals={k: r.band(v) for k, v in fit(rates, ERROR).items()},
        stops=list(STOPS),
        predicted=ports(expected),
        observed=ports(direct),
        no_electric=ports(control),
        last_two_prices=(-np.angle(direct[-2:] / direct[-3:-1])).tolist(),
    )


if __name__ == "__main__":
    e.cli(read, __file__)
