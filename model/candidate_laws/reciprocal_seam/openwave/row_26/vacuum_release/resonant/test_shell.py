"""Read the stationary ring as a graph of 60 distinct colour words."""

from fractions import Fraction as Q
from itertools import permutations
import json

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.measure import (
    HERE,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.shell import (
    RING,
    bound,
)

D = json.loads((HERE / "readings.json").read_text())


def test_electric_separation():
    m = D["shell"]["moves"]
    assert len(m) == 90
    for i in range(10):
        live = []
        for x in m:
            if x["start"] != i:
                continue
            a = x["difference"]
            b = x["error"]
            if x["end"] is None:
                assert (a - b) * 1000 > 154 * 2**46
            else:
                live.append(x)
                assert abs(a) <= b
        assert sorted(abs(x["write"]) for x in live) == [0, 1, 4]
        assert {x["end"] for x in live} == {i, (i - 1) % 10, (i + 1) % 10}


def test_sixty_words():
    words = []
    for h in range(5):
        for target in [(h + 2) % 5, (h + 3) % 5]:
            for tags in permutations([1, 2, 3]):
                cols = iter(tags)
                words.append(
                    tuple(
                        0 if j == h else -3 if j == target else next(cols)
                        for j in range(5)
                    )
                )
    assert len(set(words)) == 60
    W = np.zeros((60, 60))
    d = D["signal"]["gaps"][0]
    visibility = np.exp(-D["calibration"]["kernel"][0] / 72)
    for i, w in enumerate(words):
        for a in range(5):
            b = (a + 1) % 5
            v = list(w)
            v[a], v[b] = v[b], v[a]
            if tuple(v) not in words:
                continue

            def q(n):
                return min(n, 1)

            W[words.index(tuple(v)), i] = (
                -(visibility ** ((q(w[a]) - q(w[b])) ** 2)) / 2
            )
    # The additional zero-current colour exchange contributes -1/2
    # on the permutation-symmetric vector, cancelling the diagonal +1/2.
    h = W + 0.5 * np.eye(60)
    np.testing.assert_allclose(h, h.T, atol=1e-14)
    np.testing.assert_allclose(np.linalg.eigvalsh(h)[[0, -1]][0], -d / 2, atol=1e-8)
    vector = np.tile(np.repeat([1.0, 0.0], 6), 5) / np.sqrt(30)
    local = np.repeat(np.eye(10)[0], 6) / np.sqrt(6)
    for bank in D["signal"]["release"]:
        U = expm(-1j * bank["t"] * h)
        observed = np.linalg.norm((U @ vector).reshape(10, 6)[1::2]) ** 2
        assert abs(observed - bank["right_projected"]) < 1e-9
        np.testing.assert_allclose(
            (abs(U @ local) ** 2).reshape(10, 6).sum(axis=1),
            bank["local_projected"],
            atol=1e-9,
        )


def test_integer_rim_and_release_error():
    assert RING == (0, 256, 512, 768, 1024)
    # For each edge, the two outward cuts at each end are disjoint.
    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.sphere import (
        Survey,
    )

    graph = Survey(4).g
    for row in D["shell"]["moves"]:
        a, b = row["edge"]
        used = {(a, b)}
        for i, j in [(a, b), (b, a)]:
            for k in graph[i]:
                if k == j:
                    continue
                for x in graph[k]:
                    pair = tuple(sorted((int(k), int(x))))
                    assert pair not in used
                    used.add(pair)
        assert len(used) == 13
    assert bound()(Q(8, 5)) < Q(343, 10**6)
    assert D["signal"]["release"][2]["right_band"][0] > 0.99964
    assert D["signal"]["release"][4]["right_band"][1] < 0.00102
