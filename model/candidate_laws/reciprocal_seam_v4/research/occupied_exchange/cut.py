"""Find every even local price compatible with perfect retention of the three signs."""

from collections import defaultdict
import networkx as nx

from ..free_records.box import cli
from ..tie_code.study import patterns, prefix, signed
from .nine import MIRROR


def readings(w):
    q = prefix(w)
    dual = prefix(tuple(MIRROR[t] for t in w))
    return tuple(max((a, b), (-a, -b)) for a, b in zip(q, dual, strict=True))


def residue(a, b):
    k = 3 * (a + b) % 5
    return min(k, 5 - k)


def leakage(p):
    """Count the distinct forbidden outputs at first order, in the full colour basis."""
    launch = signed(p)
    targets = {}
    for w, a in launch.items():
        for j in (2, 5):
            if (w[j] < 4) == (w[j + 1] < 4):
                continue
            y = w[:j] + (w[j + 1], w[j]) + w[j + 2 :]
            assert y not in targets and y not in launch
            targets[y] = a
    return sum(x * x for x in targets.values())


def solve():
    net = nx.Graph()
    words = defaultdict(list)
    for p in (0, 1):
        for w in patterns(p):
            words[p, w.index(4 + p) // 3].append(readings(w))
    assert len(words) == 6
    for batch in words.values():
        assert len(batch) == 27
        for col in zip(*batch, strict=True):
            net.add_edges_from((col[0], c) for c in col)
    pieces = sorted(sorted(s) for s in nx.connected_components(net))
    assert len(net) == 17 and len(pieces) == 3
    for i, part in enumerate(pieces):
        assert {residue(*x) for x in part} == {i}
    row = [min(i % 5, (-i) % 5) for i in range(10)]
    assert all(
        [residue(*x) for x in w] == row for batch in words.values() for w in batch
    )
    # If the old charge alone determines the price, identify all equal charges.
    one = net.copy()
    for a in net:
        for b in net:
            if abs(a[0]) == abs(b[0]):
                one.add_edge(a, b)
    assert nx.is_connected(one)
    return pieces, row


def read(mounted=False):
    pieces, row = solve()
    counts = [leakage(p) for p in (0, 1)]
    assert counts == [6912, 6912]
    return dict(
        launch_weight=7776,
        forbidden_weight=counts,
        opposite_representatives=[[list(x) for x in block] for block in pieces],
        rank_to_block=row,
        electric_only_classes=1,
    )


if __name__ == "__main__":
    cli(read, __file__)
