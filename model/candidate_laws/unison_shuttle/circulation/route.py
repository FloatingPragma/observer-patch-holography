"""A finite support certificate for transfers on a random Shuttle L1 opening.

Search used the first 100,000 ordinary seeds starting at zero, retaining
11 pairs with no adjacent opposites. For each ordered pair of antipodal
degree-six corners try both parities on each of four rings. Rank targets
by minimum total graph distance over matchings within signs. Move one
token at a time, taking the first safe neighbor in home and adjacency
order that reduces this minimum by one. Abandon a stuck target.

The certificate suffices without rerunning that search. It prescribes
fair outcomes with positive probability for each finite prefix. It makes
no claim about typical draws or the probability of infinite circulation.
The check below covers transfer feasibility only.
"""

import json
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ...chime import memory, sphere
from ...unison.candidate import appointments
from ...unison_loom import balance


def load():
    return json.loads(Path(__file__).with_suffix(".json").read_bytes())


def rotations(cert, phase):
    """All disjoint transfers on one write. Both phases move forward."""
    return [
        (ring[i], ring[(i + 1) % len(ring)])
        for ring, start in zip(cert["rings"], cert["parity"], strict=True)
        for i in range(start ^ (phase % 2), len(ring), 2)
    ]


def check():
    cert = load()
    rng = np.random.default_rng(cert["seed"])
    q = np.array([-1, 0, 0, 0, 0, 0, 1])[rng.integers(7, size=80)]
    faces = sphere.sphere(1)
    neighbors = sphere.adjacency(faces.tolist())
    info = dict(
        level=1,
        faces=faces.tolist(),
        neighbors=neighbors,
        ballots=rng.permutation(80).tolist(),
    )
    info["partners"] = appointments(info)[0]
    edges = memory.chart(info)[0]
    graph = np.zeros((42, 42), int)
    graph[tuple(edges.T)] = 1
    dist = shortest_path(graph, directed=False, unweighted=True)
    # The nearest-opposite settlement argument uses the dual graph diameter.
    dual = np.zeros((80, 80), int)
    dual[np.arange(80)[:, None], neighbors] = 1
    assert shortest_path(dual, unweighted=True).max() == 11
    poles = cert["poles"]
    path = cert["path"]
    assert [path[0], path[-1]] == poles and len(path) == 6 and dist[tuple(poles)] == 5
    assert len(set(path)) == 6 and set(abs(x) for x in cert["weights"]) == {1}
    D = balance.design(info)[0].astype(int)
    C = balance.loops(info, D).astype(int)
    address = {tuple(edge): k for k, edge in enumerate(edges)}
    w = np.zeros(120, int)
    for a, b, sign in zip(path[:-1], path[1:], cert["weights"], strict=True):
        w[address[min(a, b), max(a, b)]] = sign
    # The stored loop orientation can differ between adjacent corners.
    np.testing.assert_array_equal(w @ C, np.isin(np.arange(42), poles).astype(int))
    np.testing.assert_array_equal(abs(C[:, poles]).sum(0), [6, 6])

    low, high = D.argmax(0), D.argmin(0)
    contact = {tuple(edge): k for k, edge in enumerate(zip(low, high, strict=True))}

    def step(moves):
        # Every partial completion lies in these two supports. Consequently
        # any other contact admits holding its current loads, in any order.
        assert len({h for pair in moves for h in pair}) == 2 * len(moves)
        support = q.copy()
        gains = np.zeros(120, int)
        for a, b in moves:
            assert q[a] != 0 and q[b] == 0
            e = contact[min(a, b), max(a, b)]
            gains[e] = q[a] * D[b, e]
            support[b] = q[a]
        assert np.all(support[low] * support[high] >= 0)
        q[:] += D @ gains
        assert np.sum(q == 1) == np.sum(q == -1) == 11
        return w @ gains

    approach = [step([move]) for move in cert["moves"]]
    assert len(approach) == 36 and sum(approach) == 1
    start = q.copy()
    assert list(map(len, cert["rings"])) == [6, 16, 6, 16]
    for k, ring in enumerate(cert["rings"]):
        levels = dist[poles[k // 2], faces]
        inside = (levels.min(1) == k % 2) & (levels.max(1) == k % 2 + 1)
        assert sorted(ring) == np.flatnonzero(inside).tolist()
        sign = 1 if k < 2 else -1
        np.testing.assert_array_equal(
            q[ring], sign * (np.arange(len(ring)) % 2 == cert["parity"][k])
        )
    for phase in (0, 1):
        transfer = step(rotations(cert, phase))
        assert transfer == 2
    np.testing.assert_array_equal(q, start)
    return w


if __name__ == "__main__":
    weights = check()
    print([(int(i), int(weights[i])) for i in np.flatnonzero(weights)])
