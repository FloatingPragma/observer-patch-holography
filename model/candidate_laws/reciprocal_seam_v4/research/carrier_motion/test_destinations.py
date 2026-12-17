"""Independent route, electric, address and range checks for the booked pairs."""

from copy import deepcopy
from math import sqrt

import numpy as np
import pytest
from scipy.sparse.csgraph import shortest_path

from . import aligned
from . import destinations as d
from .test_motion import same, saved


def test_complete_returned_ball_and_receipts():
    source, data, r = d.read()
    board = aligned.patch(data)
    names, p, t, _, links = board
    pairs, graph = aligned.pair_graph(board, 32)
    start = aligned.index(board, pairs, 0, 0, 16)
    dist = shortest_path(graph, indices=start, unweighted=True)
    # This independent graph uses the pre-averaged range comparison.
    # The Collider expansion instead uses the scalar products of the ends.
    stops = np.flatnonzero(dist <= d.HORIZON)
    expected = {tuple(sorted(names[pairs[j]].tolist())): int(dist[j]) for j in stops}
    assert len(expected) == len(stops)
    rows = r["reports"]
    obs = np.repeat(np.arange(d.HORIZON + 1), r["sizes"])
    assert {
        tuple(a): int(n) for (_, a, _), n in zip(rows, obs, strict=True)
    } == expected
    assert len(rows) == 22298
    assert not ((abs(t[pairs[stops]]) >= 64) | (abs(p[pairs[stops]]) >= 64)).any()
    ids = {int(name): k for k, name in enumerate(names)}
    for k, (prev, end, reports) in enumerate(rows[1:], 1):
        old = rows[prev][1]
        assert len(set(old + end)) == 4 and prev < k
        crossings = []
        for a, b, l, rhs in reports:
            assert l == -rhs and abs(l) == 1 and a < b
            u, v = (a, b) if l < 0 else (b, a)
            assert u in old and v in end and ids[v] in links[ids[u]]
            crossings.append((u, v))
        assert len({u for u, _ in crossings}) == len({v for _, v in crossings}) == 2
    # Witness signs are used, independently of the presence list.
    bad = deepcopy(r)
    edge = bad["reports"][1][2][0]
    edge[2], edge[3] = edge[3], edge[2]
    with pytest.raises(AssertionError):
        d.decode(source, board, bad)


def test_sighting_pairs_in_three_coordinates():
    out = d.run()
    same(out, saved("destinations"))
    source, data, r = d.read()
    board = aligned.patch(data)
    _, p, t, h, _ = board
    _, ids, count, _, _ = d.decode(source, board, r)
    i, j = ids.T
    keep = h[i] == 0
    # No chart fit. Reconstruct the integer metric from the two possible
    # assignments of the actual endpoint count triples.
    addr = data["ab"].astype(np.int64)
    full = np.column_stack([addr, -addr.sum(axis=1)])
    loc = full[ids[keep]]
    assert np.array_equal(p[i[keep]], p[j[keep]])
    coords = np.column_stack([p[i], (t[i] + t[j]) // 2, abs(t[i] - t[j]) // 2]).astype(
        np.int64
    )[keep]
    assert len(coords) == len(np.unique(coords, axis=0)) == 11778
    assert not ((coords.sum(axis=1)) % 2).any()
    # With unchanged first coordinate the last two differ by equal
    # parity. Thus distinct sites have squared separation >= 2 B².
    packed = (coords - coords[0]) ** 2 @ [3, 1, 1]
    assert packed.max() == 784 and packed[1:].min() >= 2
    assert (1 + 28 * sqrt(2)) ** 2 < 1649 < len(loc)
    for q in [*out["grid"]["stations"], *out["grid"]["mirror"], out["fifth"]["report"]]:
        s = int(np.searchsorted(np.flatnonzero(keep), q))
        exact = np.minimum.reduce(
            [((loc - f) ** 2).sum(axis=(1, 2)) for f in [loc[s], loc[s, ::-1]]]
        )
        np.testing.assert_array_equal(exact, (coords - coords[s]) ** 2 @ [3, 1, 1])
        if q == out["fifth"]["report"]:
            np.testing.assert_allclose(
                d.fifth_range(board, r)[keep], d.B**2 * exact, rtol=0, atol=1e-10
            )
    above, below = out["grid"]["mirror"]
    assert count[above] == count[below] == 6
    assert out["fifth"]["mirror_squares_over_B2"] == [208, 160]
    # Leave the sightings unchanged, substitute the opposite terminal
    # increments. The independent detector must follow the increments.
    corrupted = deepcopy(r)
    corrupted["reports"][above][2] = r["reports"][below][2]
    measured = d.fifth_range(board, corrupted)
    assert measured[above] == measured[below]
    assert out["grid"]["opposite_range_squares_over_B2"] == [
        [20, 56, 32, 16],
        [20, 56, 32, 32],
    ]
    assert len(set(out["grid"]["reports"])) == 392
    for n, single, pair, radius in out["even_counts"]:
        s = n // 2
        sites = {
            (a, b)
            for a in range(-s, s + 1)
            for b in range(-s, s + 1)
            if abs(a + b) <= s
        }
        assert len(sites) == single and len(packed[count[keep] <= n]) == pair
        assert packed[count[keep] <= n].max() == radius
    a, b = out["equal_distance"]
    assert a["writes"] == b["writes"] == 24
    assert a["square_in_B_units"] == b["square_in_B_units"] == 200
    assert [1597158414 in z["sightings"] for z in [a, b]] == [True, False]
