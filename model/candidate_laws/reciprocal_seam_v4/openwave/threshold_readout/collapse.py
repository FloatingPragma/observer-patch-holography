"""Two integer waves and an electric-price comparison from terminal returns."""

from itertools import pairwise

import networkx as nx
import numpy as np

from ...dynamics import Sector
from ...research.free_records.box import cli
from ..joint_field import vacuum
from . import extent

TRAIN = 36
HOLD = 43


def loops():
    graph = nx.Graph(sorted(vacuum.modes()[0].seams))
    graph.remove_edges_from(pairwise(extent.GUIDE))
    return [nx.shortest_path(graph, j, i) for i, j in pairwise(extent.GUIDE)]


def probe(n, fine):
    a = -1 if fine else 1
    return np.tile([1, a, 0, -a, -1, 0], n // 6)[:-1]


def returns(chart, u, factor=1.0):
    s, at, order = extent.setup(len(u) + 1, chart)
    assert at[0] == 0
    r = Sector(s.edges, dict(zip(s.owners, s.initial)), -2 + u[order])
    if factor != 1.0:  # Deliberately altered price, both stop and release arms.
        r.electric *= factor
    out = []
    for t in [*range(TRAIN + 1), HOLD]:
        z = np.exp(3j * t * r.electric[0]) * r.evolve(3 * t)[0]
        out.append([(1 + z.real) / 2, (1 + z.imag) / 2])
    return np.array(out)


def decode(ports, n):
    z = (2 * np.asarray(ports) - 1) @ [1, 1j]
    train = z[:-1]
    y = np.r_[train, train[-1:0:-1].conj()]
    k = np.arange(TRAIN)
    diff = k - k[:, None]
    w, v = np.linalg.eigh(y[diff])
    if w[-n] < 1e-7 or max(abs(w[:-n])) > 1e-7:
        raise ValueError("Incomplete or inconsistent return history")
    v = v[:, -n:] / np.sqrt(w[-n:])
    roots = np.linalg.eigvals(v.conj().T @ y[diff + 1] @ v)
    assert max(abs(abs(roots) - 1)) < 1e-10
    angles = np.sort((-np.angle(roots) + 1) % (2 * np.pi) - 1)
    powers = np.exp(-1j * np.outer(np.arange(TRAIN + 1), angles))
    weights = np.linalg.lstsq(powers, train, rcond=None)[0]
    assert min(weights.real) > 0 and max(abs(weights.imag)) < 1e-10
    held = np.exp(-1j * HOLD * angles) @ weights.real
    assert abs(held - z[-1]) < 1e-10
    return angles, float(abs(held - z[-1]))


def trial(chart, u, factor=1.0):
    n = len(u) + 1
    ports = returns(chart, u, factor)
    angles, error = decode(ports, n)
    return dict(ports=ports.tolist(), angles=angles.tolist(), held_error=error)


def infer(u, plus, minus):
    s = extent.signs(len(u) + 1)
    a, b = np.array(plus), np.array(minus)
    return float(sum(a - b) / (24 * sum(s @ u)))


def read(mounted=False):
    chart = extent.wiring(mounted)
    _, chi, digest = extent.calibration()
    guides = {}
    for n in (6, 12):
        h, _, waves = extent.ruler(n, chart)
        base = trial(chart, np.zeros(n - 1, int))
        data = dict(zero=base, first_gap=base["angles"][1] - base["angles"][0])
        for fine, name in enumerate(("broad", "fine")):
            u = probe(n, fine)
            j = n * (1 + fine) // 3 - 1
            power = int(u @ u)
            np.testing.assert_allclose(u / np.sqrt(power), waves[:, j], atol=1e-13)
            plus, minus = trial(chart, u), trial(chart, -u)
            a, b = plus["angles"], minus["angles"]
            price = infer(u, a, b)
            assert abs(price - chi) < 1e-12
            correction = base["angles"][0] - (a[0] + b[0]) / 2
            data[name] = dict(
                setting=u.tolist(),
                neutral_sum=float(h[j]),
                plus=plus,
                minus=minus,
                inferred_price=price,
                screening=correction,
                normalized=1 - correction / (3 * chi * power),
            )
        guides[str(n)] = data
    for name in ("broad", "fine"):
        for arm in ("plus", "minus"):
            a, b = (guides[n][name][arm]["angles"] for n in ("6", "12"))
            np.testing.assert_allclose(a, b[::2], atol=1e-12, rtol=0)
    u = probe(12, True)
    changed = [trial(chart, v, 1.05) for v in (u, -u)]
    control = infer(u, *(r["angles"] for r in changed))
    assert abs(control / chi - 1.05) < 1e-10
    return dict(
        chart=chart,
        returns_on_exterior=loops(),
        origin_sha256=digest,
        electric_price=chi,
        train_through=TRAIN,
        held_sweep=HOLD,
        guides=guides,
        fine12_changed=dict(arms=changed, inferred_price=control),
    )


if __name__ == "__main__":
    cli(read, __file__)
