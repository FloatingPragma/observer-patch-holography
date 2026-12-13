"""The 96-seat path, the balanced source and a cut of its local service histories."""

import networkx as nx
import numpy as np

from ..work.source_check import PINS, RUNS, SEED, sphere
from ..work.rule import repair, exchange

PATH = (
    3328,
    3331,
    3329,
    3340,
    3334,
    3335,
    3332,
    3376,
    3352,
    3355,
    3353,
    3358,
    3346,
    3347,
    3344,
    3520,
    3424,
    3427,
    3425,
    3436,
    3439,
    3437,
    3434,
    3445,
    3453,
    3455,
    3452,
    3441,
    3418,
    3419,
    3416,
    4708,
    4711,
    4709,
    4717,
    4714,
    4715,
    4712,
    4804,
    4848,
    4851,
    4849,
    4860,
    4854,
    4855,
    4852,
    4840,
    4756,
    4759,
    4757,
    4765,
    4762,
    4763,
    4760,
    2340,
    2360,
    2363,
    2361,
    2366,
    2354,
    2355,
    2352,
    2328,
    676,
    679,
    677,
    685,
    682,
    693,
    695,
    692,
    660,
    744,
    747,
    746,
    749,
    741,
    743,
    740,
    552,
    564,
    567,
    566,
    572,
    575,
    574,
    569,
    522,
    525,
    527,
    524,
    513,
    515,
    512,
    256,
    0,
)
# Additional fixed stocks. Oriented paths start at their junctions.
LEFT = (3328, 3072, 2816, 2819)
RIGHT = (0, 1024, 768, 771)
NEGATIVE = (4757, 4790)
SOURCE = PATH.index(4757)


def chart(mounted=False):
    graph, loads, _, _ = sphere(4, mounted)
    assert nx.shortest_path_length(graph, PATH[0], PATH[-1]) + 1 == len(PATH)
    tree = nx.Graph()
    for path in (PATH, LEFT, RIGHT, NEGATIVE):
        nx.add_path(tree, path)
    assert nx.is_tree(tree) and all(graph.has_edge(*e) for e in tree.edges)
    # The active path is isolated. Only specified exterior links carry flux.
    held = {i: 1 for i in LEFT[1:] + RIGHT[1:]}
    held[4790] = -3
    q = {i: held.get(i, 0) for i in tree}
    q[4757] = -3
    assert sum(q.values()) == 0
    f = []
    for i, j in zip(PATH, PATH[1:]):
        tree.remove_edge(i, j)
        f.append(sum(q[a] for a in nx.node_connected_component(tree, i)))
        tree.add_edge(i, j)
    assert f == [3] * SOURCE + [-3] * (len(PATH) - 1 - SOURCE)
    arms = repair(6, 0, f[SOURCE], 0)
    assert len(arms) == 4 and all(x.admitted for x in arms)
    for x in arms:
        i = SOURCE + int(x.term.right == 5)
        assert (x.term.flux, x.reserve) == tuple(side[SOURCE] for side in dressed(i))
        assert x.term.amplitude * 2 == (1 if i > SOURCE else -1)
    assert {x.term.collar for x in arms} == {(0, 2), (1, 2)}
    with np.load(RUNS / f"level4-seed{SEED}.npz", allow_pickle=False) as data:
        raw = data["primary_rows"]
        depth = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
        seats = data["neighbors"]

    def priority(i, k):
        return int(depth[i, np.flatnonzero(seats[i] == k)[0]])

    order = []
    for i, k in zip(PATH, PATH[1:]):
        rank = priority(i, k)
        assert rank and rank == priority(k, i)
        order.append(rank)
    assert order[SOURCE] == 1
    return dict(
        level=4,
        seed=SEED,
        manifest_sha256=PINS[4][0],
        archive_sha256=PINS[4][1],
        owners=list(PATH),
        priority=order,
        held=[list(path) for path in (LEFT, RIGHT, NEGATIVE)],
        archived_loads_at_launch_link=[loads[i] for i in PATH[SOURCE : SOURCE + 2]],
        fresh_loads_at_launch_link=[2, 0],
        initial_reserves=0,
    )


def dressed(lower):
    """The lower's rank determines all link readings and local reserves."""
    f = tuple(3 - 3 * (j >= SOURCE) - 3 * (j >= lower) for j in range(len(PATH) - 1))
    return f, tuple(9 - x * x for x in f)


def check_funding():
    # A full transfer in either direction, conditioned only on the local
    # link and its store. The neutral tag moves without any change.
    count = 0
    for k in range(len(PATH) - 1):
        for x in (4, 5):
            for a, b in ((0, x), (x, 0)):
                # Only the side of a spectator relative to the cut matters.
                choices = (
                    [k if a == 5 else k + 1]
                    if x == 5
                    else [i for i in (k - 1, k + 2) if 0 <= i < len(PATH)]
                )
                for here in choices:
                    after = (k + 1 if a == 5 else k) if x == 5 else here
                    f, r = dressed(here)
                    dest, budget = dressed(after)
                    out = exchange(a, b, f[k], r[k])
                    assert out.admitted
                    assert (out.term.left, out.term.right) == (b, a)
                    assert (out.term.flux, out.reserve) == (dest[k], budget[k])
                    assert all(
                        f[j] == dest[j] and r[j] == budget[j]
                        for j in range(len(r))
                        if j != k
                    )
                    count += 1
        # Booked terminal test of the two adjacent occupied ranks.
        for a, b in ((4, 5), (5, 4)):
            here = k + int(b == 5)
            f, r = dressed(here)
            dest, budget = dressed(k + int(a == 5))
            out = exchange(a, b, f[k], r[k])
            assert out.admitted and (out.term.flux, out.reserve) == (dest[k], budget[k])
            count += 1
    # One tie would be blocked after the lower arrives if its released
    # energy were removed before the inverse comparison.
    assert not exchange(0, 5, 0, 0).admitted
    return count


def cuts(order):
    """Edge j has visits at H_j+2n. Neighbours alternate in priority order."""
    heights = [0]
    for a, b in zip(order, order[1:]):
        if a == b:
            raise ValueError("Priorities tie at one owner")
        heights.append(heights[-1] + (1 if a < b else -1))
    # A legal release cut after a finite prefix of vacancy visits.
    start = max(heights)
    start += (SOURCE - start) % 2
    return [h - start for h in heights]


def dispatch(order, n):
    """Order by original sweep and priority, restricted to a finite cut interval."""
    offset = cuts(order)
    visits = []
    for k, h in enumerate(offset):
        for layer in range(h % 2, n, 2):
            visits.append(((layer - h) // 2, order[k], k, layer))
    visits.sort()
    latest = {}
    for _, _, k, layer in visits:
        for owner in (k, k + 1):
            if owner in latest and latest[owner] >= layer:
                raise ArithmeticError("Reordered an owner's visits")
            latest[owner] = layer
    return visits
