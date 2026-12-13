"""Release two fresh neutral singles on every priority-ordered Level 1 contact."""

import argparse
from itertools import combinations
import json

import networkx as nx
import numpy as np

from ....reciprocal_seam.electric import repair_terms
from ..work.rule import exchange
from ..pair_band.projection import PACKET, SEVEN, SHARP
from ..work.source_check import PINS, RUNS, SEED, sphere


PATH = (0, 3, 1, 25, 66, 67, 64, 46)
LAUNCHES = dict(sharp=SHARP, seven=SEVEN, packet=PACKET)
READS = (0, 1, 2, 4, 8, 16, 32, 64)


def chart(mounted=False):
    g, _, _, _ = sphere(1, mounted)
    assert len(g) == 80 and g.size() == 105 and nx.is_connected(g)
    assert nx.is_path(g, PATH) and nx.shortest_path_length(g, PATH[0], PATH[-1]) == 7
    with np.load(RUNS / f"level1-seed{SEED}.npz", allow_pickle=False) as data:
        ranks = np.ascontiguousarray(data["primary_rows"][:, 8:14]).view("<u2")
        peers = data["neighbors"]

    def priority(i, j):
        return int(ranks[i, np.flatnonzero(peers[i] == j)[0]])

    order = sorted((priority(i, j), i, j) for i, j in g.edges)
    assert all(k > 0 and k == priority(j, i) for k, i, j in order)
    assert len({(k, a) for k, i, j in order for a in (i, j)}) == 2 * len(order)
    return g, order


def addresses(g):
    pairs = list(combinations(sorted(g), 2))
    index = np.empty((len(g), len(g)), dtype=int)
    for k, (i, j) in enumerate(pairs):
        index[i, j] = index[j, i] = k
    ranges = dict(nx.all_pairs_shortest_path_length(g))
    distance = np.array([ranges[i][j] for i, j in pairs])
    return index, distance


def prepare(index, path):
    state = np.zeros((len(index) * (len(index) - 1) // 2, len(LAUNCHES)), complex)
    for col, launch in enumerate(LAUNCHES.values()):
        for (x, y), amp in launch.items():
            state[index[path[x], path[y]], col] = amp
    return state / np.linalg.norm(state, axis=0)


def support(index, i, j):
    other = [v for v in range(len(index)) if v not in (i, j)]
    return index[i, other], index[j, other]


def visit(state, dephased, left, right):
    a, b = state[left], state[right]
    diff = (0.5 + 0.5j) * (b - a)
    state[left], state[right] = a + diff, b - diff
    avg = (dephased[left] + dephased[right]) / 2
    dephased[left] = dephased[right] = avg


def read(prob, distance):
    assert np.max(abs(prob.sum(axis=0) - 1)) < 1e-12
    return {
        k: [round(float(x), 12) for x in prob[distance <= k].sum(axis=0)]
        for k in (4, 6)
    }


def trial(g, order, path=PATH):
    index, distance = addresses(g)
    state = prepare(index, path)
    dephased = abs(state) ** 2
    ops = [support(index, i, j) for _, i, j in order]
    out = {}
    for n in range(max(READS) + 1):
        if n:
            for left, right in ops:
                visit(state, dephased, left, right)
        if n in READS:
            out[n] = dict(
                coherent=read(abs(state) ** 2, distance),
                dephased=read(dephased, distance),
            )
    return out


def calibrate(g):
    """Two releases of the 12-16 tie with the second upper held at 46."""
    for i, j in ((0, 0), (4, 0), (0, 4), (4, 4)):
        (old,) = repair_terms(i, j, 0)
        assert (old.left, old.right, old.amplitude, old.flux) == (i, j, 1, 0)
        move = exchange(i, j, 0, 0)
        assert move.admitted and move.term.flux == move.reserve == 0
    assert g.has_edge(12, 16)
    index, distance = addresses(g)
    state = np.zeros(len(distance), complex)
    state[index[12, 46]] = 1
    p = abs(state) ** 2
    ref = index[16, 46]
    out = []
    for n in range(3):
        if n:
            visit(state, p, *support(index, 12, 16))
        out.append([round(float(abs(state[ref]) ** 2), 12), float(p[ref]), 0])
    assert out == [[0, 0, 0], [0.5, 0.5, 0], [1, 0.5, 0]]
    return out


def run(mounted=False):
    g, order = chart(mounted)
    path_order = [e for e in order if e[1] in PATH and e[2] in PATH]
    assert len(path_order) == 7
    _, distance = addresses(g)
    # Same launch, holder count and degree of freedom, alternating chain.
    line = nx.path_graph(len(g))
    alternating = [(i % 2, i, i + 1) for i in range(len(g) - 1)]
    return dict(
        level=1,
        seed=SEED,
        manifest_sha256=PINS[1][0],
        archive_sha256=PINS[1][1],
        owners=len(g),
        contacts=len(order),
        launch_order=list(LAUNCHES),
        path=list(PATH),
        path_visits=path_order,
        uniform_pair_counts={k: int((distance <= k).sum()) for k in (4, 6)},
        pair_count=len(distance),
        calibration_16=calibrate(g),
        parent_fixed=read(abs(prepare(addresses(g)[0], PATH)) ** 2, distance),
        all_contacts=trial(g, order),
        path_only=trial(g, path_order),
        alternating_line=trial(line, sorted(alternating), tuple(range(36, 44))),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.mounted), indent=2))
