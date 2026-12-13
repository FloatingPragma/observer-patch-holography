"""Finite bounds on first reports of a central gap, with reassembly allowed."""

from fractions import Fraction as F

import numpy as np

from . import escape as e


def transfer():
    """One zero across one live report. Prove hop probability > .49."""
    omega2 = F(31416, 40000) ** 2 + F(1, 64)
    h = (F(31415, 40000) * (1 - omega2 / 6 + omega2**2 / 120 - omega2**3 / 5040)) ** 2
    assert h > F(49, 100)
    # .49 u <= (sqrt(v')+sqrt(.51 v))^2 <= 1.7 v' + (17/7)*.51 v
    assert F(17, 10) / F(49, 100) < 4
    assert (F(17, 10) + F(17, 7) * F(51, 100)) / F(49, 100) < 6
    return h


def limit(m):
    """Number of markers m and 12-m other reports. Count time in sweeps."""
    n = (12 - m) // 2
    slopes = sum(6**i for i in range(1, n + 1))
    a = 1 + (m + 1) * slopes
    b = (m - 1) * slopes + (14 + 6 * (m - 1)) * ((slopes - n) // 5)
    return dict(markers=m, each_side=n, rate_denominator=a, mean_limit=b)


def masks(w):
    q = np.asarray(e.m.Q)[w]
    cuts = np.cumsum(q, axis=1)
    energy = (cuts**2).sum(axis=1)
    gap = (q == 0) & (np.cumsum(q != 0, axis=1) == 4)
    balanced = gap & (cuts == 0)
    high = gap.any(1) & ~balanced.any(1)
    assert energy[high].min() == 52 and energy.min() == 12
    return dict(
        charged=gap.any(1),
        balanced=balanced.any(1),
        balanced_vacancy=(balanced & (w == 0)).any(1),
        unbalanced=high,
        occupied=((w == 0) & (np.cumsum(w != 0, axis=1) == 5)).any(1),
    )


def price_floor():
    # Combine D >= (A+2C)/24 and E >= A/144 using 141 D + 594 E.
    assert F(141, 24) + F(594, 144) == 10 and 2 * F(141, 24) >= 10
    assert 141 + 10 == 151 and 594 + 10 == 4 * 151
    q = 12 + F(40, 151)
    return dict(mean_Q=str(q), mean_per_visit=str(q / 108))


def binary(x):
    """Calibrate one joint event on all six launches. Keep the initial misses."""
    bank = e.tomography(x.reshape(-1, 6))
    rounded = [round(r / 10000) for r in bank]
    grant = [r * 10000 for r in rounded]
    value = np.linalg.eigvalsh(e.certify(grant, 0))[0]
    floor = int(value * 10**6)
    e.certify(grant, floor * 10**6)
    return dict(millionths=floor, frequencies_1e8=rounded)


def next_sweep(layers, higher, x, blocked=False):
    """The high-Q determinant selection leaves a single bit in the record."""
    data = e.m.sector(12)[0]
    w, _, _, cuts = data
    swaps, d = e.projection()
    v = np.zeros((len(w), 5, 6), complex)
    v[higher] = d[None, :, None] * x[:, None, :]
    phase = np.exp(-1j * (cuts**2).sum(1) / 108)[:, None, None]
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in swaps]
    if blocked:
        # Suppress only colour rank 3 meeting colour rank 4.
        turns[2] = np.eye(5)
    for layer in layers:
        v *= phase
        for k in layer:
            e.m.gate(k, data, turns)(v)
    flat = v.reshape(-1, 6)
    np.testing.assert_allclose(flat.conj().T @ flat, x.conj().T @ x, atol=1e-13, rtol=0)
    closed = ~masks(w)["charged"]
    sites = np.nonzero(w == 1)[1].reshape(len(w), 6)
    compact = (sites[:, 5] - sites[:, 0] < 9) & (sites[:, 3] - sites[:, 2] == 1)
    z = v[closed & compact]
    octet = z - d[None, :, None] * (d @ z)[:, None, :]
    return v[closed], octet


def return_test(layers, higher, x, denominator):
    closed, octet = next_sweep(layers, higher, x)
    blocked, absent = next_sweep(layers, higher, x, True)
    assert np.linalg.norm(absent.ravel()) < 1e-12
    result = dict(blocked_closure=binary(blocked), blocked_octet=0)
    for key, y, k in (("closure", closed, 4180), ("compact_octet", octet, 89)):
        event = binary(y)
        diff = [
            10000 * a - k * b
            for a, b in zip(
                event["frequencies_1e8"], denominator["frequencies_1e8"], strict=True
            )
        ]
        # Integer test of P(joint) - (k/10^4) P(higher) > 10^-6.
        e.certify(diff, 10**6)
        result[key] = dict(**event, conditional_1e4=k)
    return result


def readings(mounted, layers):
    records = {}
    for t, w, v, _, _, d, _ in e.stops(mounted, "release", (12, 20)):
        flags = masks(w)
        rates = {name: binary(v[mask]) for name, mask in flags.items()}
        selected = flags["balanced_vacancy"]
        price = (np.cumsum(np.asarray(e.m.Q)[w], axis=1) ** 2).sum(1)
        low = selected & (price == 12)
        high = selected & (price > 12)
        assert low.sum() == 180 and high.sum() == 9324 and price[high].max() == 55
        x = d @ v[high]
        rates.update(
            determinants=binary(d @ v[selected]),
            floor=binary(d @ v[low]),
            higher=binary(x),
        )
        records[str(t)] = rates
        if t == 20:
            follow = return_test(layers, high, x, rates["higher"])
    return records, follow


def read(mounted=False):
    chart = e.m.route(12, mounted)
    assert sorted(sum(chart["layers"], [])) == list(range(11))
    trials, follow = readings(mounted, chart["layers"])
    return dict(
        manifest=e.m.source(mounted)[0]["manifest_sha256"],
        **chart,
        hop_millionths=int(transfer() * 10**6),
        charged=limit(4),
        occupied=limit(2),
        stationary_floor=price_floor(),
        free=trials,
        selected_20_to_24=follow,
    )


if __name__ == "__main__":
    e.cli(read, __file__)
