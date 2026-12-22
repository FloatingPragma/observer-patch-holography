"""Predict withheld opening reports, first forward, then from both sides."""

import json

import numpy as np
from scipy.sparse import csr_matrix, eye
from scipy.sparse.csgraph import shortest_path

from ..radial.sky import directions
from . import packet, read

WINDOWS = ((366, 642), (642, 1060), (1060, 1400))


def normalize(x):
    return x / x.sum(axis=0, keepdims=True)


def forecasts(training, q0, g, lap):
    # P applies one interval's spreading to each column distribution.
    step = eye(len(g)) - csr_matrix(lap) / 6
    spread = (step @ step @ step).tocsr()
    pot = (training + q0) @ g
    log_w = (pot[:, :, None] * np.array([1, -1]) - g.diagonal()[None, :, None] / 2) / 3
    weights = np.exp(log_w - log_w.max(axis=1, keepdims=True))
    past = np.empty_like(weights)
    independent = np.empty_like(weights)
    future = np.ones_like(weights)
    prior = np.ones_like(weights[0])
    for t, w in enumerate(weights):
        independent[t] = spread @ normalize(w)
        past[t] = spread @ normalize(prior * w)
        prior = spread @ past[t]
    for t in range(len(training) - 2, -1, -1):
        future[t] = spread @ normalize(weights[t + 1] * (spread @ future[t + 1]))
    combined = past * future
    return dict(
        restart=independent,
        forward=past,
        smooth=combined / combined.sum(axis=1, keepdims=True),
    )


def score(pred, obs, g):
    phi = pred @ g
    energy = read.dot(phi, pred)
    cross = read.dot(phi, obs)
    return dict(
        gain=cross / energy,
        se=np.sqrt(3 / energy),
        z=cross / np.sqrt(3 * energy),
        log_vs_zero=(cross - energy / 2) / 3,
        reverse_vs_zero=(-cross - energy / 2) / 3,
    )


def track(p, truth, dist):
    pred = p.argmax(axis=1)
    selected = p[np.arange(len(p))[:, None], truth, np.arange(2)]
    return dict(
        exact=(pred == truth).sum(axis=0).tolist(),
        hops=dist[pred, truth].mean(axis=0).tolist(),
        opposite=dist[pred, truth[:, ::-1]].mean(axis=0).tolist(),
        log_over_uniform=np.log(selected * p.shape[1]).mean(axis=0).tolist(),
    )


def segment(y, q0, g, lap, dist, k, truth):
    test = y[1::2] + q0
    observed = read.center(test)
    guesses = forecasts(y[::2], q0, g, lap)
    results = {}
    for name, p in guesses.items():
        signed = p[:, :, 0] - p[:, :, 1]
        moving = read.center(signed)
        results[name] = dict(
            absolute=score(signed, test, g),
            moving=score(moving, observed, g),
            addresses=track(p, truth[1::2], dist),
        )
        if name == "smooth":
            graph = moving @ g
            chord = moving @ k
            sparse = csr_matrix(lap)
            results[name]["shape"] = dict(
                surface_given_chord=read.fit(observed, graph, sparse, chord),
                chord_given_surface=read.fit(observed, chord, sparse, graph),
            )
    return results


def report():
    info, _ = packet.archive.inputs(packet.KEY)
    edge = packet.edges(info)
    q0 = np.asarray(info["initial_loads"], dtype=int) - 1
    lap, g = read.network(edge, len(q0))
    dist = shortest_path(csr_matrix(lap < 0), unweighted=True)
    xyz = directions(info)[:, :3]
    a, b = edge
    h2 = np.sum((xyz[a] - xyz[b]) ** 2, axis=1).mean()
    k = (h2 + 2 - 2 * (xyz @ xyz.T)) ** -0.5
    y = packet.delivery()
    _, words, _, _ = packet.old.load()
    q = (words[packet.FIRST - 1 : packet.LAST - 1, :, -1] // 3 % 3).astype(int) - 1
    if not all(np.all((q == v).sum(1) == 1) for v in (-1, 1)):
        raise ValueError("pair")
    truth = np.stack((q.argmax(1), q.argmin(1)), axis=1)
    result = {}
    for start, end in WINDOWS:
        sl = slice(start - packet.FIRST, end - packet.FIRST)
        result[str(start)] = segment(y[sl], q0, g, lap, dist, k, truth[sl])
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
