"""Ask whether 794 can locate the visiting pair from opening reports alone."""

import json

import numpy as np
from scipy.linalg import inv
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
from scipy.special import ndtr

from ..radial.sky import directions
from ..unique_return import read as trace
from . import packet

BLOCKS, WIDTH = 13, 32
HALF = WIDTH // 2


def network(edge, n):
    a, b = edge
    lap = np.zeros((n, n))
    lap[a, b] = lap[b, a] = -1
    np.fill_diagonal(lap, -lap.sum(1))
    g = inv(lap + 1 / n) - 1 / n
    np.testing.assert_allclose(lap @ g, np.eye(n) - 1 / n, atol=1e-11, rtol=0)
    return lap, (g + g.T) / 2


def pair(z, g):
    # Mean potential, including the known opening loads.
    h = g.diagonal() / 2
    score = (z - h)[:, None] - (z + h)[None, :] + g
    np.fill_diagonal(score, -np.inf)
    best = np.argwhere(score == score.max())
    return best[0], len(best) - 1


def blocks(y):
    return y[: BLOCKS * WIDTH].reshape(BLOCKS, HALF, 2, -1).mean(1)


def choose(training, q0, g):
    # Training only. No address of either traveling source enters.
    potential = (training + q0) @ g
    rows = [pair(z, g) for z in np.vstack((potential, potential.mean(axis=0)))]
    locations = np.stack([r[0] for r in rows])
    return locations[:-1], locations[-1], sum(r[1] for r in rows)


def dipoles(locations, n):
    x = np.zeros((len(locations), n))
    i = np.arange(len(locations))
    x[i, locations[:, 0]] = 1
    x[i, locations[:, 1]] = -1
    return x


def dot(a, b):
    return float(np.einsum("ij,ij->", a, b))


def blind(y, q0, g):
    train, test = blocks(y).transpose(1, 0, 2)
    loc, stationary, ties = choose(train, q0, g)
    measured = test + q0
    model = dipoles(loc, len(g))
    fixed = dipoles(np.tile(stationary, (BLOCKS, 1)), len(g))
    predicted = model @ g

    def score(path):
        phi = path @ g
        delta = path - model
        return dict(
            log_vs_zero=HALF / 3 * dot(phi, measured - 0.5 * path),
            difference_se=np.sqrt(max(0, HALF / 3 * dot(phi - predicted, delta))),
        )

    return dict(
        locations=loc.tolist(),
        fixed=stationary.tolist(),
        extra_ties=ties,
        gain=dot(predicted, measured) / dot(predicted, model),
        se=np.sqrt(3 / (HALF * dot(predicted, model))),
        per_block=(
            HALF / 3 * np.sum(predicted * (measured - model / 2), axis=1)
        ).tolist(),
        rotations=[score(np.roll(model, k, axis=0)) for k in range(BLOCKS)],
        reversed=score(-model),
        stationary=score(fixed),
        zero=score(0 * model),
    )


def reveal():
    data, words, _, _ = packet.old.load()
    first = trace.certify_pair(words)
    local = trace.local(first, **data)
    matches = [
        r
        for r in local["returns"]
        if r["out"] == [642, 1, 797] and r["back"] == [1060, 0, 797] and r["q"] == 1
    ]
    if first != 366 or len(matches) != 1:
        raise ValueError("return")
    q = (words[packet.START - 1 : packet.END - 1, :, -1] // 3 % 3).astype(int) - 1
    if not all(np.all((q == v).sum(1) == 1) for v in (-1, 1)):
        raise ValueError("pair")
    return np.stack((q.argmax(1), q.argmin(1)), axis=1)


def evaluate(locations, actual, lap):
    graph = csr_matrix(lap < 0)
    predicted = np.asarray(locations)
    truth = actual[: BLOCKS * WIDTH].reshape(BLOCKS, HALF, 2, 2)[:, :, 1, :]
    dist = shortest_path(graph, indices=predicted.ravel(), unweighted=True)
    dist = dist.reshape(BLOCKS, 2, -1)

    def errors(target):
        return dist[np.arange(BLOCKS)[:, None, None], np.arange(2), target]

    e = errors(truth)
    return dict(
        per_block=e.mean(1).tolist(),
        exact=(e == 0).sum((0, 1)).tolist(),
        reversed=errors(truth[:, :, ::-1]).mean((0, 1)).tolist(),
        rotations=[
            errors(np.roll(truth, s, axis=0)).mean((0, 1)).tolist()
            for s in range(BLOCKS)
        ],
    )


def center(x):
    return x - x.mean(axis=0)


def fit(y, x, sparse, other=None):
    # y = measured divergence, x = predicted potential. sparse is the Laplacian.
    if other is not None:
        lo = sparse.dot(other.T).T
        x = x - other * (dot(x, lo) / dot(other, lo))
    weight = dot(x, sparse.dot(x.T).T)
    gain = dot(x, y) / weight
    se = np.sqrt(3 / weight)
    return dict(gain=gain, se=se, z=gain / se, log_vs_zero=gain**2 * weight / 6)


def timing(y, g, actual, sparse):
    pos, neg = actual.T
    a, b = center(g[pos]), -center(g[neg])
    yy = center(y)
    residual = yy - sparse.dot((a + b).T).T
    shifts = np.arange(1, len(y))
    # Squared distance between aligned and shifted fields. The mean cancels.
    later = np.roll(pos, 1)
    costs = []
    for k in shifts:
        d2 = 2 * (g[pos, pos].sum() - g[pos, later].sum())
        delta = a - np.roll(a, k, axis=0)
        costs.append([d2 / 6 + dot(delta, residual) / 3, np.sqrt(d2 / 3)])
        later = np.roll(later, 1)
    log, se = np.asarray(costs).T
    return dict(
        double=fit(yy, a, sparse, b),
        vacancy=fit(yy, b, sparse, a),
        both=fit(yy, a + b, sparse),
        best_rival=int(shifts[log.argmin()]),
        min_log_advantage=log.min(),
        errors=int((log <= 0).sum()),
        min_expected_z=se.min() / 2,
        union_error=float(ndtr(-se / 2).sum()),
        all_costs_and_se=costs,
    )


def shape(y, actual, edge, g, sparse, xyz):
    a, b = edge
    h2 = np.sum((xyz[a] - xyz[b]) ** 2, axis=1).mean()
    k = (h2 + 2 - 2 * (xyz @ xyz.T)) ** -0.5
    pos, neg = actual.T
    surface = center(g[pos] - g[neg])
    chord = center(k[pos] - k[neg])
    yy = center(y)
    return dict(
        softening=np.sqrt(h2),
        surface=fit(yy, surface, sparse),
        chord=fit(yy, chord, sparse),
        surface_given_chord=fit(yy, surface, sparse, chord),
        chord_given_surface=fit(yy, chord, sparse, surface),
    )


def report():
    info, _ = packet.archive.inputs(packet.KEY)
    edge = packet.edges(info)
    q0 = np.asarray(info["initial_loads"], dtype=int) - 1
    lap, g = network(edge, len(q0))
    y = packet.meters()
    test = blind(y, q0, g)
    actual = reveal()
    distance = evaluate(test["locations"], actual, lap)
    sparse = csr_matrix(lap)
    return dict(
        blind=test,
        hops=distance,
        timing=timing(y, g, actual, sparse),
        shape=shape(y, actual, edge, g, sparse, directions(info)[:, :3]),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
