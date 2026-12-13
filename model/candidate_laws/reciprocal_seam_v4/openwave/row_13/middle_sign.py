"""A single-guide terminal sign comparison against two recapture controls."""

import json
from pathlib import Path

import numpy as np

from . import history_sign as history
from . import retention_sign as r

e = r.e
PHASE = (3 + 4j) / 5


def detector(words, swap, u):
    ranks = np.nonzero(words == 1)[1].reshape(-1, 6)
    middle = (ranks[:, 2] == 5) & (ranks[:, 3] == 6)
    mask = middle & (words[:, 7] != 1)
    flip = np.outer(u, u.conj())
    odd = (np.eye(5) - swap) / 2

    def read(x, broad=False):
        y = x[middle if broad else mask]
        n = x.shape[-1]

        def gram(z):
            f = z.reshape(-1, n)
            return f.conj().T @ f

        def trial(z):
            return gram(odd @ (y + (z - 1) * (flip @ y)))

        a, b = trial(PHASE), trial(-PHASE)
        return dict(
            meeting=gram(y),
            odd=trial(1),
            positive=a,
            negative=b,
            answer=(gram(x) + a - b) / 2,
        )

    return read


def challenge(chart, control, compare, d, u):
    data, spaces, ids = e.m.sector(12)
    price = (data[-1] ** 2).sum(1)
    sweep, _ = r.apparatus(data, spaces, ids, price, chart["layers"])
    labels = [*control["middle"], control["initial"][1]]
    indices = [
        np.flatnonzero((data[0] == list(map(int, word))).all(1)).item()
        for word in labels
    ]
    v = np.zeros((len(data[0]), 5, 3), complex)
    v[indices, :, np.arange(3)] = np.stack([u, u, d])
    records = []
    for sweep_count in range(1, 4):
        sweep(v, False)
        bank = compare(v)
        if sweep_count == 1:
            broad = compare(v, True)
            adverse = np.diag(broad["answer"]).real[:2].tolist()
            marked = [
                {k: float(t[j, j].real) for k, t in bank.items()} for j in range(2)
            ]
        records.append({k: float(t[2, 2].real) for k, t in bank.items()})
    return dict(
        middle=control["middle"],
        after_one=marked,
        ignoring_site_7=adverse,
        split=labels[2],
        after_split=records,
    )


def read(mounted=False):
    prior = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())
    chart = e.m.route(12, mounted)
    assert all(prior[k] == v for k, v in chart.items())
    assert prior["manifest"] == e.m.source(mounted)[0]["manifest_sha256"]
    swaps, d = e.projection()
    u = (d + 1j * swaps[2] @ d) / (1 + 1j)
    observations = {}
    attempts = {}
    for t, words, x, *_ in e.stops(mounted, "release", range(4, 77, 4)):
        if t == 4:
            compare = detector(words, swaps[2], u)
            split = prior["control"]["initial"][1]
            pick = np.flatnonzero((words == list(map(int, split))).all(1)).item()
        observations[str(t)] = history.ports(**compare(x))
        if t in (36, 40):
            attempts[str(t)] = (abs(d @ x[pick]) ** 2).tolist()
    return dict(
        manifest=prior["manifest"],
        **chart,
        unit=history.UNIT,
        free=observations,
        split_on_six_inputs=attempts,
        controls=challenge(chart, prior["control"], compare, d, u),
    )


if __name__ == "__main__":
    e.cli(read, __file__)
