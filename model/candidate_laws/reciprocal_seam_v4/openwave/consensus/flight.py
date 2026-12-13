"""Read signs at every switch of the two-upper head-on comparison."""

from itertools import combinations
import json
from pathlib import Path
from math import pi

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from ...research.free_records.box import cli
from ..local_energy.binding import apparatus

G = pi / 4
SOURCE = Path(__file__).with_name("headon.json")


def bank(pairs, layer):
    index = {p: i for i, p in enumerate(pairs)}
    a, b, double = [], [], []
    for i, pair in enumerate(pairs):
        for e in layer:
            after = set(pair) ^ {e, e + 1}
            if len(after) == 2:
                j = index[tuple(sorted(after))]
                if i < j:
                    a.append(i)
                    b.append(j)
            if not after:
                double.append(i)
    return np.array(a), np.array(b), np.array(double)


def generator(contacts, size, free):
    a, b, both = contacts
    row = np.r_[a, b, a, b, both]
    col = np.r_[a, b, b, a, both]
    vec = np.r_[
        np.ones(2 * len(a)), -np.ones(2 * len(a)), 2 * free * np.ones(len(both))
    ]
    return coo_matrix((G * vec, (row, col)), shape=(size, size)).tocsr()


def signs(v, contacts):
    a, b, both = contacts
    odd = np.sum(abs(v[a] - v[b]) ** 2, axis=0) / 2
    occupied = np.sum(abs(v[both]) ** 2, axis=0)
    return np.stack((odd, occupied), axis=1)


def pulse(j):
    return np.where(abs(j) < 4, np.cos(pi * j / 8) / 2, 0)


def read(mounted=False):
    chart = apparatus(mounted)
    data = json.loads(SOURCE.read_bytes())
    n = len(data["sites"])
    for key in ("sites", "priority"):
        assert data[key] == chart[key][: len(data[key])]
    assert data["manifest_sha256"] == chart["manifest_sha256"]
    pairs = list(combinations(range(n), 2))
    x, y = np.transpose(pairs)
    banks = [bank(pairs, layer) for layer in data["layers"]]
    m = len(banks)
    assert m == 5
    rates = np.array(
        [
            pi / a["denominator"] * (1 if a["direction"] == "inward" else -1)
            for a in data["runs"]
        ]
    )
    start = (pulse(x - 15) * pulse(y - 28))[:, None] * np.exp(
        1j * np.outer(x - y + 13, rates)
    )
    trials = []
    for free, name in enumerate(("registered", "free")):
        v = start.copy()
        live = [generator(b, len(pairs), free) for b in banks]
        records = [signs(v, banks[0])]
        prices = [records[0] @ [2 * G, 2 * G * free]]
        changes = []
        for t in range(60):
            k = t % m
            v = expm_multiply(-1j * live[k], v)
            after = signs(v, banks[k])
            np.testing.assert_allclose(after, records[-1], rtol=0, atol=1e-13)
            assert np.allclose(np.sum(abs(v) ** 2, axis=0), 1, rtol=0, atol=1e-13)
            if (t + 1) % m == 0:
                for j, run in enumerate(data["runs"]):
                    r = run["records"][(t + 1) // m][name]
                    p = abs(v[:, j]) ** 2
                    assert abs(p @ (y == x + 1) - r["adjacent"]) < 1e-11
                    assert abs(p @ (y - x) - r["gap"]) < 1e-11
            records.append(signs(v, banks[(k + 1) % m]))
            prices.append(records[-1] @ [2 * G, 2 * G * free])
            changes.append((records[-1] - after) @ [2 * G, 2 * G * free])
        for j, run in enumerate(data["runs"]):
            h = np.array(prices)[:, j]
            w = np.array(changes)[:, j]
            assert abs(h[-1] - h[0] - w.sum()) < 1e-12
            reports = np.array(records)[:, j, :]
            trials.append(
                dict(
                    model=name,
                    denominator=run["denominator"],
                    direction=run["direction"],
                    incoming=float(h[0]),
                    outgoing=float(h[-1]),
                    supplied=float(w[w > 0].sum()),
                    returned=float(-w[w < 0].sum()),
                    net=float(w.sum()),
                    last_switch=float(w[-1]),
                    sign_only_net=float(2 * G * (reports[-1, 0] - reports[0, 0])),
                    sums=reports.round(14).tolist(),
                )
            )
    return dict(
        release=data["release"],
        manifest_sha256=data["manifest_sha256"],
        layers=data["layers"],
        readings="sum odd, sum double on next matching at counts 0 to 60",
        trials=trials,
    )


if __name__ == "__main__":
    cli(read, __file__)
