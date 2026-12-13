"""Independent cut-mask readout and active-link evolution of the two trees."""

from itertools import product
import json
from pathlib import Path
import networkx as nx
import numpy as np
from scipy.linalg import expm

from ...runner import check
from . import shape

SAVED = json.loads(Path(shape.__file__).with_suffix(".json").read_bytes())


def test_receipt():
    check(shape.read(), SAVED)


def masks(row, q):
    # Draw a sign flip on each edge with probability 1/4. Root choice cancels.
    links = row["edges"]
    graph = nx.Graph(links)
    cuts = []
    for edge in links:
        g = graph.copy()
        g.remove_edge(*edge)
        cuts.append(
            [int(i not in nx.node_connected_component(g, 0)) for i in range(10)]
        )
    bits = np.array(list(product((0, 1), repeat=9)))
    signs = 1 - 2 * ((bits @ cuts) % 2)
    weights = np.prod(np.where(bits, 0.25, 0.75), axis=1)
    assert weights.sum() == 1
    # Deduplicate the charge reports. Each mask is applied to actual terminal readings.
    uniq, index = np.unique(q, axis=0, return_inverse=True)
    marked_q = uniq @ signs.T
    marked_n = (uniq != 0).astype(int) @ signs.T
    result = ((marked_q * marked_n) @ weights) / 24
    return result[index.ravel()]


def links(row, words, q):
    graph = nx.Graph(row["edges"])
    index = {tuple(w): j for j, w in enumerate(words)}
    outputs = []
    for a, b in row["edges"]:
        tree = graph.copy()
        tree.remove_edge(a, b)
        price = q[:, list(nx.node_connected_component(tree, a))].sum(axis=1) ** 2
        swapped = words.copy()
        swapped[:, [a, b]] = words[:, [b, a]]
        twin = np.array([index[tuple(w)] for w in swapped])
        keep, send = np.empty((2, len(words)), complex)
        pairs = np.column_stack((price, price[twin]))
        for x, y in np.unique(pairs, axis=0):
            h = np.diag([x, y]) / 108 + np.pi / 4 * np.array([[1, -1], [-1, 1]])
            sel = (price == x) & (price[twin] == y)
            keep[sel], send[sel] = expm(-1j * h)[:, 0]
        outputs.append((price, twin, keep, send))
    return outputs


def test_cut_experiment():
    _, _, chart = shape.groups.charts(False)
    for row, measured in zip(chart["layouts"], SAVED["layouts"], strict=True):
        words = shape.camera.sector(row)[0]
        q = np.array([0, 1, 1, 1, 0, -3])[words]
        probe = masks(row, q)
        terms = links(row, words, q)
        v = np.zeros(len(words), complex)
        for sign in (1, -1):
            word = list(row["colours"])
            word[0], word[9] = 5, 4
            word[3], word[6] = (4, 5) if sign > 0 else (5, 4)
            v[np.all(words == word, axis=1)] = sign / np.sqrt(2)
        for t, reading in enumerate(measured["series"]):
            assert abs(abs(v) ** 2 @ probe - reading["mask"]) < 2e-13
            if t == shape.FINAL:
                break
            layer = row["layers"][t % len(row["layers"])]
            idle = sum(price for k, (price, *_) in enumerate(terms) if k not in layer)
            v *= np.exp(-1j * idle / 108)
            for k in layer:
                _, twin, keep, send = terms[k]
                v = keep * v + send * v[twin]


def test_profiles_and_controls():
    for layout in SAVED["layouts"]:
        panel = layout["series"]
        assert min(min(x["eight"]) for x in panel[4:11]) > 0.0096
        assert max(max(x["eight"]) for x in panel[20:26]) < -0.00138
        for t in shape.DETAIL:
            obs = panel[t]
            np.testing.assert_allclose(
                sum(np.array(obs["eight_" + k]) for k in ("upper", "lower", "colour")),
                obs["eight"],
                atol=1e-13,
            )
            a = layout["controls"][str(t)]
            assert (
                abs(2 * a["copied"]["mask"] - obs["mask"] - a["reversed"]["mask"])
                < 2e-13
            )
        assert min(panel[8]["nine_low"]) > 0.008
        assert panel[8]["any_moment"][0] > 0.63 and panel[22]["any_moment"][1] < -0.009
        assert panel[8]["groups"][1] > 0.036 and panel[22]["groups"][2] < -0.009
        assert (
            sum(panel[8]["fixed_nine"]) > 0.016
            and sum(panel[22]["fixed_nine"]) < -0.0048
        )
