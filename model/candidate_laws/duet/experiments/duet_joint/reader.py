"""Read the two endpoint rates from reciprocal returns before using the clocks."""

import numpy as np

from ..duet_watch.balance.reader import P, bands, resolve


def address_counts(early, adj, partner, shots):
    if (
        early.shape != (20, 20, 5)
        or (early < 0).any()
        or (early.sum(axis=(0, 2)) != shots).any()
    ):
        raise ValueError("Check publication")
    back = [early[partner[i], i, adj[partner[i]].index(i)] for i in range(20)]
    odd = [early[i, i, 4] for i in range(20)]
    return np.array(back), np.array(odd)


def measure(back, odd, partner, shots):
    a = (1 - np.sqrt(bands(back, shots)[::-1])) / 2
    if np.min(a) <= 0:
        raise ValueError("Unresolved reflection")
    reverse = a[::-1, [partner[i] for i in range(20)]]
    rates = np.sqrt(3 * a * (1 + a / reverse))
    cost = bands(odd, shots) / (4 * a[::-1])
    work = 128 * np.sqrt(cost) / rates[::-1]
    return rates, work


def discrete(back, odd, partner, shots):
    rates, work = measure(back, odd, partner, shots)
    if np.max(rates[0]) > P or np.max(work[0]) > 32:
        raise ValueError("Outside calibration")
    prices = resolve(np.maximum(0, -64 * np.log(rates[::-1] / P)))
    w = resolve(np.minimum(work, 32))
    if np.ptp(w):
        raise ValueError("No common payment")
    return P * np.exp(-prices / 64), int(w[0])


def field(p, w, adj, partner, stops, local=False):
    """Evolve the twenty projected readings and reconstruct all final slots."""
    rows = np.asarray(adj)
    laplace = np.zeros((20, 20))
    weight = 1 / (1 / p[:, None] + 1 / p[rows])
    if local:
        weight = np.broadcast_to(p[:, None] / 2, weight.shape)
    edge = p[:, None] * weight / 3
    b = (p * w / 128) ** 2
    v = np.sqrt(np.column_stack([edge, 1 - edge.sum(axis=1) - b, b]))
    laplace[np.arange(20)[:, None], rows] = -2 * np.sqrt(
        edge * (p[rows] ** 2 / 6 if local else p[rows] * weight / 3)
    )
    np.fill_diagonal(laplace, 2 * edge.sum(axis=1) + 4 * b)
    reverse = np.array([[adj[j].index(i) for j in row] for i, row in enumerate(adj)])

    def send(x):
        return np.column_stack([x[rows, reverse], x[:, 3], -x[:, 4]])

    state = np.zeros((2, 20, 5))
    state[0, 5, adj[5].index(partner[5])] = 1
    prev = (v * state[0]).sum(axis=1)
    state[1] = send(2 * v * prev[:, None] - state[0])
    now = (v * state[1]).sum(axis=1)
    out = []
    for n in range(1, max(stops) + 1):
        if n > 1:
            state[n % 2] += 2 * (send(v * now[:, None]) - v * prev[:, None])
            prev, now = now, 2 * now - prev - laplace @ now
        if n in stops:
            out.append((state[n % 2] ** 2).sum(axis=1))
    return np.array(out)


def predict(early, adj, partner, shots, stops):
    back, odd = address_counts(early, adj, partner, shots)
    p, w = discrete(back, odd, partner, shots)
    return (
        p,
        w,
        np.array(
            [
                field(p, w, adj, partner, stops),
                field(p, w, adj, partner, stops, local=True),
                field(p, 0, adj, partner, stops),
            ]
        ),
    )
