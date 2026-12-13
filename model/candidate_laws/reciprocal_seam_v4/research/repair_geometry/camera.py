"""Registered release of the two measured trees with the six seed colours intact."""

from itertools import product

import networkx as nx
import numpy as np

from ...dynamics import RATE
from ..common_source.motion import COUNTS
from ..contact_price import release
from ..free_records.box import cli
from ..tie_code.study import Q, camera as c
from .geometry import charts


def sector(row):
    # Three labels of each of colours 1 and 3, two U and two L.
    words = np.array(list(release.words(counts=(3, 0, 3, 2, 2))), dtype=np.int16)
    stride = 6 ** np.arange(9, -1, -1, dtype=np.int64)
    codes = words @ stride
    assert words.shape == (25200, 10) and (np.diff(codes) > 0).all()
    graph = nx.Graph(row["edges"])
    cuts = []
    for a, b in row["edges"]:
        g = graph.copy()
        g.remove_edge(a, b)
        cuts.append([int(j in nx.node_connected_component(g, a)) for j in range(10)])
    flux = np.array(Q)[words] @ np.array(cuts).T
    assert np.all(np.array(Q)[words].sum(axis=1) == 0)
    return words, stride, codes, flux


def inputs(row, owners, witness, data):
    support = {}
    for pair in product(*c.camera.born(owners, witness["strict_links"])):
        word = list(row["colours"])
        key = tuple(t.collar for t in pair)
        for t, (a, b) in zip(pair, row["strict"], strict=True):
            word[a], word[b] = t.left, t.right
        loc = data[2].searchsorted(word @ data[1])
        assert list(data[0][loc]) == word
        support.setdefault(key, {})[loc] = float(pair[0].amplitude * pair[1].amplitude)
    assert len(support) == 4
    x = next(iter(support.values()))
    assert len(x) == 4 and all(t == x for t in support.values())
    # Each pair of columns is a coherent pair of minority alternatives.
    v = np.zeros((len(data[0]), 4), complex)
    for i, a in x.items():
        word = data[0][i]
        j = int(word[3] == word[9])
        v[i, 2 * (word[9] - 4) + j] = 4 * a
    np.testing.assert_array_equal(v.sum(axis=0).reshape(2, 2).sum(axis=1), [0, 0])
    np.testing.assert_array_equal(v.conj().T @ v, np.eye(4))
    return v


def gates(row, data):
    words, stride, codes, flux = data
    for k, (a, b) in enumerate(row["edges"]):
        new = codes + (words[:, b] - words[:, a]) * (stride[a] - stride[b])
        flip = codes.searchsorted(new)
        np.testing.assert_array_equal(codes[flip], new)
        np.testing.assert_array_equal(np.delete(flux[flip] - flux, k, axis=1), 0)
        d = (flux[flip, k] ** 2 - flux[:, k] ** 2) / 216
        freq = np.hypot(RATE, d)
        factor = np.exp(-1j * (RATE + d))
        keep = factor * (np.cos(freq) + 1j * d * np.sin(freq) / freq)
        send = factor * (1j * RATE * np.sin(freq) / freq)
        yield keep[:, None], send[:, None], flip


def readout(row, data):
    words = data[0]
    charges = np.array(Q)[words][:, :9]
    hops = np.array(row["distances"])
    enclosed = np.stack(
        [charges[:, hops <= r].sum(axis=1) / 3 for r in range(4)], axis=1
    )
    total = charges.sum(axis=1)
    assert set(total) == {-1, 0, 3}
    neg_moment = -(charges @ (hops**2)) / 3
    triples = charges.reshape(-1, 3, 3).sum(axis=2)
    original = ((triples == -1) | (triples == 2)).all(axis=1)
    exact = ((words[:, :9].reshape(-1, 3, 3) > 3).sum(axis=2) == 1).all(axis=1)

    def assess(prob, p):
        ok = total == 3 * p
        np.testing.assert_allclose(prob.sum(), 1, atol=3e-12, rtol=0)
        return dict(
            classes=[float(prob[total == v].sum()) for v in (-1, 0, 3)],
            enclosed=(prob @ enclosed).tolist(),
            matched_enclosed=((prob * ok) @ enclosed).tolist(),
            matched_moment=float((prob * ok) @ neg_moment),
            matched_centre_positive=float(prob[ok & (enclosed[:, 0] > 0)].sum()),
            matched_centre_negative=float(prob[ok & (enclosed[:, 0] < 0)].sum()),
            matched_triples=float(prob[ok & original].sum()),
            matched_one_weak_each=float(prob[ok & exact].sum()),
        )

    def compare(v):
        out = {}
        for p, k in enumerate(("N", "P")):
            a, b = v[:, 2 * p], v[:, 2 * p + 1]
            out[k] = assess(abs(a + b) ** 2 / 2, p)
            out[k + "_reversed"] = assess(abs(a - b) ** 2 / 2, p)
            out[k + "_copied"] = assess((abs(a) ** 2 + abs(b) ** 2) / 2, p)
        return out

    return compare


def run(row, owners, witness):
    data = sector(row)
    v = inputs(row, owners, witness, data)
    terms = list(gates(row, data))
    phase = np.exp(-1j * (data[3] ** 2).sum(axis=1) / 108)[:, None]
    compare = readout(row, data)
    charges = np.array(row["settled"][:9])
    hops = np.array(row["distances"])
    old = [int(charges[hops <= r].sum()) for r in range(4)]
    readings = []
    for t in range(max(COUNTS) + 1):
        if t in COUNTS:
            readings.append(dict(count=t, **compare(v)))
        if t < max(COUNTS):
            v *= phase
            for j in row["layers"][t % len(row["layers"])]:
                a, b, s = terms[j]
                v = a * v + (b * v)[s]
    return dict(
        centre_key=row["keys"][row["centre"]],
        archived_enclosed_thirds=old,
        readings=readings,
    )


def read(mounted=False):
    owners, panel, record = charts(mounted)
    return dict(
        manifest_sha256=record["manifest_sha256"],
        layouts=[
            run(d, owners, w)
            for d, w in zip(record["layouts"], panel["witnesses"], strict=True)
        ],
    )


if __name__ == "__main__":
    cli(read, __file__)
