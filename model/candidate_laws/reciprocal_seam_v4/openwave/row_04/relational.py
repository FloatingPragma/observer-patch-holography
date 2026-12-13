"""Global colour singlet on a prepared guide and the local determinant control."""

from collections import defaultdict
from hashlib import sha256
from itertools import combinations, pairwise, permutations, product
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ...dynamics import Sector
from ...research.free_records.box import cli
from . import polarized as p


def exterior(chart):
    """Extend the balanced exterior with neutral groups of three colours and one lower."""
    balance = p.neutralize(chart)
    with np.load(p.source.RUNS / "level4-seed2026120113.npz") as run:
        ports, _ = p.source.native_inputs(
            run["neighbors"], run["reverse"], run["primary_rows"]
        )
    g = nx.Graph((i, int(j)) for i, row in enumerate(ports) for _, j in row)
    sites = chart["holders"]
    g.remove_edges_from(pairwise(sites))
    held = dict(chart["held"]) | p.EXTRA
    component = max(nx.connected_components(g), key=len)
    free = sorted(component - set(sites) - set(held))
    needed = 2 * len(sites) - balance["held_colours"]
    assert needed % 3 == 0 and len(free) >= 4 * needed // 3
    for j in range(4 * needed // 3):
        held[free[j]] = 5 if j % 4 == 3 else 1
    # Keep all prior writes, then balance the extra groups along a fixed tree.
    charge = np.zeros(len(ports), int)
    charge[sites] = 1
    for j, label in held.items():
        charge[j] = {1: 1, 5: -3}[label]
    writes = chart["fixed"] + p.WRITES
    residual = charge.copy()
    for i, j, x in writes:
        residual[i] -= x
        residual[j] += x
    for i, j in reversed(list(nx.bfs_edges(g, min(component), sort_neighbors=sorted))):
        if residual[j]:
            writes.append([j, i, int(residual[j])])
            residual[i] += residual[j]
            residual[j] = 0
    for i, j, x in writes:
        assert g.has_edge(i, j)
        charge[i] -= x
        charge[j] += x
    assert not np.any(charge)
    auxiliaries = sorted(j for j, v in held.items() if v == 1)
    assert len(auxiliaries) == 2 * len(sites)
    raw = json.dumps([sorted(held.items()), writes], separators=(",", ":")).encode()
    return dict(
        component=len(component),
        available=len(free),
        held_colours=len(auxiliaries),
        held_lowers=len(held) - len(auxiliaries),
        first_four=auxiliaries[:4],
        held_and_writes_sha256=sha256(raw).hexdigest(),
    )


def alternating(word):
    return (-1) ** sum(a > b for a, b in combinations(word, 2))


def column(n, marked):
    """Integer products of determinants. Each physical position is a fundamental."""
    v = defaultdict(int)
    rest = sorted(set(range(n)) - set(marked))
    for first in permutations(marked):
        for others in permutations(rest):
            for triples in product(permutations((1, 2, 3)), repeat=n):
                word = [0] * (3 * n)
                sign = 1
                for j, (a, b, c) in enumerate(triples):
                    word[(first + others)[j]] = a
                    word[n + 2 * j : n + 2 * j + 2] = b, c
                    sign *= alternating((a, b, c))
                v[tuple(word)] += sign
    return {k: x for k, x in v.items() if x}


def columns(n):
    pairs = list(combinations(range(n), 2))
    v = [column(n, pair) for pair in pairs]
    keys = sorted(set().union(*v))
    a = np.array([[c.get(w, 0) for c in v] for w in keys])
    return pairs, keys, a


def experiment(n):
    pairs, keys, a = columns(n)
    gram = a.T @ a
    assert np.array_equal(
        6 * gram,
        gram[0, 0]
        * np.array(
            [[{0: 1, 1: 2, 2: 6}[len(set(s) & set(t))] for s in pairs] for t in pairs]
        ),
    )
    lookup = {w: j for j, w in enumerate(keys)}
    for j in range(n - 1):
        swap = list(range(n))
        swap[j], swap[j + 1] = swap[j + 1], swap[j]
        row = [lookup[tuple(w[k] for k in swap) + w[n:]] for w in keys]
        col = [pairs.index(tuple(sorted((swap[x], swap[y])))) for x, y in pairs]
        np.testing.assert_array_equal(a[row], a[:, col])
    return dict(
        active=n, held=2 * n, placements=len(pairs), words=len(keys), gram=gram.tolist()
    )


def sign_test():
    native = Sector([(0, 1), (1, 2)], {0: 1, 1: 2, 2: 3}, [0, 0])
    odd = np.array([alternating(w) for w in native.words])
    even = np.ones_like(odd)
    assert not native.electric.any()
    for swap in native.swaps:
        np.testing.assert_array_equal(odd[swap], -odd)
        np.testing.assert_array_equal(even[swap], even)
    for v, phase in ((odd, -1j), (even, 1)):
        u = v / np.sqrt(len(v))
        np.testing.assert_allclose(native.evolve(1, u), phase * u, atol=1e-14, rtol=0)
    return dict(
        determinant_odd=1,
        symmetric_odd=0,
        determinant_phase=[0, -1],
        symmetric_phase=[1, 0],
    )


def read(mounted=False):
    chart = p.step.wire(mounted)
    src = Path(__file__).with_name("walls.json").read_bytes()
    d = json.loads(src)
    assert d["manifest_sha256"] == chart["manifest_sha256"]
    return dict(
        release=chart["release"],
        archive_sha256=chart["archive_sha256"],
        manifest_sha256=chart["manifest_sha256"],
        seed=chart["seed"],
        walls_sha256=sha256(src).hexdigest(),
        active=len(chart["holders"]),
        exterior=exterior(chart),
        integer_examples=[experiment(n) for n in (3, 4)],
        control=sign_test(),
        within_four_lower=min(min(r["4"]) for r in d["raw"]),
    )


if __name__ == "__main__":
    cli(read, __file__)
