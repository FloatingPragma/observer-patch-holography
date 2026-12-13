"""Read a rank-dependent price on one link and predict a released encounter."""

from itertools import combinations

import numpy as np
from scipy.linalg import expm

from ...research.free_records.box import cli
from ..rest_reference.refraction import IV, angle, band, frequencies
from . import interleaved as m

HERE = 7
TRAIN = (20, 0)
COMPANIONS = (0, 5, 12, 18, 20)
ERROR = "0.00001"
STOPS = (1, 2, 5, 6, 7, 20)


def decode(ports, error="0"):
    p, o = frequencies(ports, error)
    if not p > 0:
        raise ValueError("Unresolved transfer")
    ratio = (1 - 2 * o) / p
    h = IV.sqrt(1 + (ratio / 2) ** 2)
    g = angle(IV.sqrt(p) * h) / h
    return g, ratio * g


def local(law, pair):
    central = law.edges.index(tuple(m.SITES[HERE : HERE + 2]))
    assert central in law.layers[0]
    coords = np.array(sorted(pair, key=pair.get))
    at = np.any(coords == HERE + 1, axis=1)
    matrix = expm(-1j * law._generator(law.layers[0]))
    result = {}
    for j in COMPANIONS:
        z = matrix[:, pair[tuple(sorted((HERE, j)))]]
        p = float(np.linalg.norm(z[at]) ** 2)
        odd = float(np.linalg.norm(z - z[law.swaps[central]]) ** 2 / 4)
        result[j] = [p, odd]
    return result


def train(ports, error="0"):
    (g1, left), (g2, right) = [decode(ports[j], error) for j in TRAIN]
    return dict(
        exchange=(g1 + g2) / 2,
        left=left,
        right=right,
        chi=(left - right) / 32,
        mean=(left + right) / 2,
    )


def forecast(layers, g, dl, dr, discount=True):
    # Each rank contributes its price on every wait. Remove that incident
    # price from the two-column visit to avoid billing the same count twice.
    words = np.array(list(combinations(range(m.N), 2)))
    pos = {tuple(x): j for j, x in enumerate(words)}
    v = np.zeros(len(words), complex)
    v[pos[5, 7]] = 1.0
    seen = np.any(words == HERE, axis=1)
    idle = np.exp(-1j * (words @ np.array([dl, dr])))
    steps = []
    for d in (dl, dr):
        h = np.array([[g, -g], [-g, g + d]])
        steps.append(expm(-1j * h) @ np.diag([1.0, np.exp(1j * d)]))
    result = []
    for count in range(1, STOPS[-1] + 1):
        v *= idle
        for i in layers[(count - 1) % len(layers)]:
            if not discount:
                v[pos[i, i + 1]] *= np.exp(-2j * g)
            for r in range(2):
                start = np.flatnonzero((words[:, r] == i) & (words[:, 1 - r] != i + 1))
                end = start + (m.N - i - 2 if r == 0 else 1)
                assert (words[end, r] == i + 1).all() and (
                    words[end, 1 - r] == words[start, 1 - r]
                ).all()
                v[[start, end]] = steps[r] @ v[[start, end]]
        if count in STOPS:
            result.append(float(np.linalg.norm(v[seen]) ** 2))
    return result


def read(mounted=False):
    chart = m.wiring(mounted)
    law, pair = m.prepare(chart, 0)
    other = m.prepare(chart, 17)
    data = local(law, pair)
    shifted = local(*other)
    fit = train(data)
    g, dl, dr = (float(fit[k].mid) for k in ("exchange", "left", "right"))
    chi = float(fit["chi"].mid)
    settings = []
    for u, reports in ((0, data), (17, shifted)):
        for j, ports in reports.items():
            _, d = decode(ports)
            price = 8 * u * chi + (dl if j > HERE else dr)
            w = np.hypot(g, price / 2)
            p = float((g * np.sin(w) / w) ** 2)
            predicted = [p, 0.5 * (1 - p * price / g)]
            np.testing.assert_allclose(ports, predicted, atol=2e-13, rtol=0)
            settings.append(
                dict(
                    offset=u,
                    companion=j,
                    ports=ports,
                    price=float(d.mid),
                    interval=band(decode(ports, ERROR)[1]),
                    prediction=predicted,
                )
            )
    layers = [[m.SITES.index(law.edges[k][0]) for k in group] for group in law.layers]
    v = law.launch() * 0
    v[pair[5, 7]] = 1
    seen = np.any(np.asarray(sorted(pair, key=pair.get)) == HERE, axis=1)
    observed = [float(np.linalg.norm(law.evolve(t, v)[seen]) ** 2) for t in STOPS]
    predicted = forecast(layers, g, dl, dr)
    np.testing.assert_allclose(predicted, observed, atol=1e-12, rtol=0)
    return dict(
        **chart,
        layers=layers,
        reader=m.SITES[HERE : HERE + 2],
        train_companions=list(TRAIN),
        estimated={k: float(z.mid) for k, z in fit.items()},
        error=float(ERROR),
        bounds={k: band(z) for k, z in train(data, ERROR).items()},
        offset17_bounds={k: band(z) for k, z in train(shifted, ERROR).items()},
        settings=settings,
        flight=dict(
            launch=[5, 7],
            counts=list(STOPS),
            predicted=predicted,
            observed=observed,
            no_discount=forecast(layers, g, dl, dr, False),
            no_electric=forecast(layers, g, 0.0, 0.0),
        ),
    )


if __name__ == "__main__":
    cli(read, __file__)
