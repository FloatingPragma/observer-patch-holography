"""A second probe reads the response of two mobile lowers to a pure incident wave."""

from itertools import combinations, pairwise

import networkx as nx
import numpy as np
from scipy.linalg import expm, schur

from . import mixed_scale as m
from . import rank_price as r

SITES = m.GUIDE[:6]
BONDS = list(pairwise(SITES))
PAIRS = list(combinations(range(6), 2))
CUTS = [0, 1, 3, 4]
A = np.array([1, 0, 0, 0, -1])
B = np.array([0, 1, 0, -1, 0])
STOPS = (0, 1, 2, 4)
WINDOW = 256
ERROR = "1e-8"


def wiring(mounted):
    rec, graph = m.wiring(mounted)
    graph.add_edges_from(m.EDGES[5:])
    # No internal field with the two lowers on opposite ends.
    need = dict.fromkeys(graph, 0)
    need.update(dict.fromkeys(SITES, 1))
    need[SITES[0]] = need[SITES[-1]] = -3
    need[0] = need[1] = 1
    base = []
    for i, j in reversed(list(nx.bfs_edges(graph, 0, sort_neighbors=sorted))):
        if need[j]:
            base.append([j, i, need[j]])
            need[i] += need[j]
            need[j] = 0
    assert not any(need.values())
    paths = [[j + 1, nx.shortest_path(graph, *BONDS[j][::-1])] for j in CUTS]
    return dict(
        **{k: rec[k] for k in ["release", "seed", "manifest_sha256", "archive_sha256"]},
        holders=list(SITES),
        priorities=rec["priorities"][:5],
        exterior=base,
        exterior_charges=[[0, 1], [1, 1]],
        paths=paths,
    )


def sector(chart, u):
    labels = dict.fromkeys(SITES, 1)
    labels[SITES[0]] = labels[SITES[-1]] = 5
    order = np.argsort(chart["priorities"], kind="stable")
    s = m.Sector([BONDS[k] for k in order], labels, u[order])
    assert [sorted(order[list(x)]) for x in s.layers] == [[2], [1, 3], [0, 4]]
    return s, np.array(s.fluxes)[:, np.argsort(order)] - u


def calibrate(chart):
    law, fields = sector(chart, np.zeros(5, int))
    # Start the lowers at 2,5 with zero on the middle cut.
    col = np.flatnonzero((fields == [4, 4, 0, 0, 0]).all(1)).item()
    v = law.evolve(1, np.eye(15)[col])
    p = float(abs(v[law.swaps[0, col]]) ** 2)
    odd = float(np.linalg.norm(v - v[law.swaps[0]]) ** 2 / 4)
    g, step = r.decode([p, odd])
    gd, dd = r.decode([p, odd], ERROR)
    h = m.ruler(chart, 6)
    for v, j in [(A + B, 2), (A - B, 4)]:
        k = np.arccos(1 - h[j - 1])
        wave = np.sin(k * np.arange(1, 6)) / np.sqrt(3)
        np.testing.assert_allclose(wave, v / 2, atol=1e-14, rtol=0)
    return dict(
        transfer=p,
        odd=odd,
        g=float(g.mid),
        chi=float(step.mid) / 16,
        g_interval=r.band(gd),
        chi_interval=r.band(dd / 16),
        probability_error=float(ERROR),
        ruler=h[[1, 3]].tolist(),
    )


def prediction(u, g, chi, remove=False):
    # Rank potentials and contacts, independently of the native field generator.
    left, right = np.array(PAIRS).T
    c = np.r_[0, np.cumsum(u)]
    assert c[-1] == 0
    d = 8 * chi * (c[left] + c[right])
    if not remove:
        d += 16 * chi * (5 + left - right)
    f = np.eye(15)
    for group in ([2], [1, 3], [0, 4]):
        h = np.diag(d)
        for i, pair in enumerate(PAIRS):
            for k in group:
                if k in pair and k + 1 not in pair:
                    j = PAIRS.index(tuple(x + (x == k) for x in pair))
                    h[i, i] += g
                    h[j, j] += g
                    h[i, j] = h[j, i] = -g
        f = expm(-1j * h) @ f
    fields = 4 * (
        (left[:, None] > np.arange(5)).astype(int) - (right[:, None] <= np.arange(5))
    )
    return f, fields


def flights(f):
    z = np.empty((WINDOW + 1, 15), complex)
    z[0] = 1 / np.sqrt(15)
    for k in range(WINDOW):
        z[k + 1] = f @ z[k]
    # The two-port decoder subtracts one, so even a tiny drift in total
    # probability looks like a change in phase. Check unitarity and the
    # accumulated drift before restoring unit norm on each terminal copy.
    np.testing.assert_allclose(f.conj().T @ f, np.eye(15), rtol=0, atol=1e-13)
    norms = np.linalg.norm(z, axis=1)
    np.testing.assert_allclose(norms, 1, rtol=0, atol=1e-12)
    return z / norms[:, None]


def select(data):
    return np.array([*(data[j] for j in STOPS), data[1:].mean(axis=0)])


def long_average(f, observable):
    t, w = schur(f, output="complex")
    assert np.linalg.norm(t - np.diag(t.diagonal())) < 1e-13
    gaps = abs(t.diagonal()[:, None] - t.diagonal()) + np.eye(15)
    assert gaps.min() > 0.001
    a = w.conj().T @ (np.ones(15) / np.sqrt(15))
    z = w * a
    coeff = z.conj().T @ np.diag(observable) @ z
    bound = np.sum(2 * abs(coeff - np.diag(coeff.diagonal())) / gaps)
    return float(coeff.trace().real), float(bound)


def ports(chart, u, j, states, scale=1.0):
    arms = []
    for y in (-1, 1):
        field = u.copy()
        field[j] += y
        s, _ = sector(chart, field)
        parked = m.exterior_square(chart, chart["paths"], field)
        h = s._generator(s.layers[0]) + (scale - 1) * np.diag(s.electric)
        arm = expm(-1j * h) * np.exp(-1j * scale * parked / 108)
        arms.append(states @ arm.T)
    a, b = arms
    return np.array([(abs(a + z * b) ** 2).sum(1) / 4 for z in (1, -1j)]).T


def read_field(bank, sign):
    z = (2 * bank[:, 0] - 1) + 1j * (2 * bank[:, 1] - 1)
    price = -sign * np.angle(z[1] * z[0].conj()) / 16
    return price, -4 * (z[2:] * z[0].conj()).imag / np.sin(16 * price)


def trial(chart, u, g, chi):
    s, fields = sector(chart, u)
    f = np.eye(15)
    for layer in s.layers:
        f = expm(-1j * s._generator(layer)) @ f
    states = flights(f)
    bank = []
    recovered = []
    for j in CUTS:
        sign = 1 if j < 2 else -1
        sharp = np.eye(15)[np.flatnonzero(fields[:, j] == 4 * sign)[0]]
        raw = ports(chart, u, j, np.vstack((s.launch(), sharp, states)))
        a = np.vstack((raw[:2], select(raw[2:])))
        bank.append(a.tolist())
        price, value = read_field(a, sign)
        assert abs(price - chi) < 1e-13
        recovered.append(value)
    means = np.array(recovered).T
    sharp = select(abs(states) ** 2 @ fields)[:, CUTS]
    np.testing.assert_allclose(means, sharp, atol=1e-12, rtol=0)
    forecast, flux = prediction(u, g, chi)
    expected = select(abs(flights(forecast)) ** 2 @ flux)[:, CUTS]
    np.testing.assert_allclose(means, expected, atol=1e-11, rtol=0)
    alt, _ = prediction(u, g, chi, remove=True)
    control = select(abs(flights(alt)) ** 2 @ flux)[:, CUTS]
    return bank, means, control, [long_average(f, fields @ v) for v in (u, A, B)]


def read(mounted=False):
    chart = wiring(mounted)
    cal = calibrate(chart)
    data = {}
    contrasts = []
    rates = {k: [0.0, 0.0] for k in ("inner_to_outer", "outer_to_inner")}
    for key, wave in (("broad", A + B), ("fine", A - B)):
        h = wave[CUTS]
        trials = [trial(chart, x * wave, cal["g"], cal["chi"]) for x in (-1, 1)]
        (lo, m0, c0, spec0), (hi, m1, c1, spec1) = trials
        (v0, b0), (v1, b1) = spec0[0], spec1[0]
        for j, name in enumerate(("inner_to_outer", "outer_to_inner"), 1):
            sign = -1 if j == 1 and key == "fine" else 1
            rates[name][0] += sign * (spec1[j][0] - spec0[j][0]) / 4
            rates[name][1] += (spec1[j][1] + spec0[j][1]) / 4
        contrasts.append(m1 - m0)
        data[key] = dict(
            minus=lo,
            plus=hi,
            gain=(1 + (m1 - m0) @ h / 8).tolist(),
            no_separation=(1 + (c1 - c0) @ h / 8).tolist(),
            infinite_gain=1 + (v1 + v0) / 8,
            window_bound=(b1 + b0) / 8,
        )
    broad, fine = contrasts
    return dict(
        chart=chart,
        calibration=cal,
        sweeps=list(STOPS),
        window=WINDOW,
        **data,
        cross_limit_and_bound=rates,
        inner_to_outer=((broad - fine) @ A[CUTS] / 4).tolist(),
        outer_to_inner=((broad + fine) @ B[CUTS] / 4).tolist(),
    )


if __name__ == "__main__":
    m.cli(read, __file__)
