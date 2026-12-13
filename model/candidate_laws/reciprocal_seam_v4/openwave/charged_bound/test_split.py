"""Independent projection, exchange and integer certificate checks."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pytest

from ...dynamics import Sector
from . import split as s


def test_gap_moves():
    # Enumerate every neighbour in both directions from literal positions.
    nodes, edges, cost = s.graph(18)
    assert len(nodes) == 4 * 816
    lookup = {tuple(node): j for j, node in enumerate(nodes)}
    seen = set()
    for j, (aa, bb, cc, rank) in enumerate(nodes):
        occ = [0, aa, aa + bb, aa + bb + cc]
        stock = dict.fromkeys(occ, 1)
        stock[occ[rank]] = -3
        q = 0
        electric = 0
        for k in range(occ[-1]):
            q += stock.get(k, 0)
            electric += q**2
        assert cost[j] == electric
        for k in range(-1, occ[-1] + 1):
            out = stock.copy()
            out[k], out[k + 1] = stock.get(k + 1, 0), stock.get(k, 0)
            pos = sorted(x for x, v in out.items() if v)
            if pos[-1] - pos[0] > 18:
                continue
            lower = [out[x] for x in pos].index(-3)
            u = lookup[(*np.diff(pos), lower)]
            if u != j:
                seen.add((j, u))
    assert len(seen) == 2 * edges.shape[1]
    assert seen == set(map(tuple, edges.T)) | set(map(tuple, edges[::-1].T))


@pytest.mark.parametrize("sign", [1, -1])
def test_registered_signs(sign):
    # Two outside vacancies restore all outgoing edge terms.
    edges = [(k, k + 1) for k in range(10)]
    word = [0, 1, 5, 2, 0, 0, 0, 0, 0, 3, 0]
    service = Sector(
        edges, dict(enumerate(word)), [0, 1, -2, -1, -1, -1, -1, -1, -1, 0]
    )
    assert service.exterior == (0,) * 11
    space = s.b.Space(1, 9)
    rng = np.random.default_rng(4242)
    reduced = rng.normal(size=(space.size, 4)) + 1j * rng.normal(size=(space.size, 4))
    reduced /= np.linalg.norm(reduced)
    expected = s.detector(space, reduced, sign, 1, 9)
    v = np.zeros(len(service.words), complex)
    separated = np.zeros(len(v), bool)
    for i, w in enumerate(service.words):
        occupied = np.flatnonzero(w)
        separated[i] = occupied[-1] - occupied[0] >= 7
        if w[0] or w[-1]:
            continue
        rank = list(occupied).index(w.index(5))
        parity = sum(i > k for i, k in combinations([z for z in w if 0 < z < 5], 2))
        v[i] = reduced[s.b.indices(occupied - 1), rank] * sign**parity / np.sqrt(6)
    assert abs(np.linalg.norm(v) - 1) < 1e-13
    electric = float(abs(v) ** 2 @ service.electric)
    guard = odd = 0.0
    for move in service.swaps:
        z = abs(v - v[move]) ** 2 / 4
        odd += z.sum()
        guard += z[separated | separated[move]].sum()
    for k, val in dict(
        electric=electric,
        odd=odd,
        guard=guard,
        witness=108 * electric + 8 * guard,
        compact=(abs(v) ** 2)[~separated].sum(),
    ).items():
        assert abs(expected[k] - val) < 1e-12


def test_replay():
    p = Path(s.__file__)
    ref = json.loads(p.with_suffix(".json").read_bytes())
    proof = s.proof()
    s.b.check(proof, {key: ref[key] for key in proof})
    assert (
        ref["joint_sha256"]
        == sha256(p.with_name("joint.json").read_bytes()).hexdigest()
    )
    assert ref["guide_sha256"] == s.b.GUIDE_SHA
    assert ref["manifest_sha256"] == s.b.setup()[0]["manifest_sha256"]
    moving = ref["symmetric"]
    assert len(moving) == 85
    s.b.check(s.trial(s.b.KICKS[1], 1, 7), moving[:8])
    assert (
        moving[0]["price"] < 19.72 / 108 < proof["split_trial"]["price"] < 19.78 / 108
    )
    assert max(t["witness"] for t in moving) < 14.737
    for t in moving:
        assert 0.0494 < t["pass_floor"] < t["compact"]
        assert abs(t["witness"] + 12 * t["pass_floor"] - 15.33) < 1e-11
    assert ref["rapid"][0]["pass_floor"] == 0


def test_price_alone():
    # The mean price alone after count zero can be matched by separate
    # mixtures of two fully split sources in the same sign sector.
    space = s.b.Space(1019, 1031)
    v = np.zeros((space.size, 4), complex)
    v[s.b.indices(np.array([0, 1, 2, 7])), 1] = 1
    sharp = s.detector(space, v, 1, space.lo, space.hi)
    assert sharp["compact"] == 0 and sharp["odd"] == 3
    assert abs(sharp["electric"] - 10 / 108) < 1e-15
    ref = json.loads(Path(s.__file__).with_suffix(".json").read_bytes())
    low = ref["split_trial"]["price"]
    assert all(low < t["price"] < sharp["price"] for t in ref["symmetric"][1:])
