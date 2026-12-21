"""Default receiving detector, a matched blank and a plain blank on L0 Duet."""

from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from functools import cache
import gzip
from hashlib import sha256
from itertools import product
import json
from math import comb, exp, pi
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from ...quantum.instrument import pair_branches
from .release import layout, encode, KINDS

BASE = Path(__file__).parent
DATA = BASE / "native.gz"
N = 512


def angles(w):
    graph, pairs, _, _ = layout()
    port = graph[0].port[pairs.index((0, w))]
    turn = law.pulse(int(port), -pi / 6)
    return abs(turn.conj().T[3, 4]) ** 2, abs(turn[3, 3]) ** 2


@cache
def setup(w, arm):
    graph, _, _, _ = layout()
    load = np.ones(20, int)
    if arm == 0:
        load[0], load[w] = 2, 0
    sim = law.ExponentialRepair(load, *graph)
    sim.reserve2[:] = 6
    sim.hands[:] = np.eye(5)[4]
    if arm == 0:
        sim.hands[0] = np.eye(5)[3]
    else:
        sim.reserve2[[0, w]] = 7
    sim.energy2 = sim.total()
    sim.check()
    return sim


def one(key):
    w, arm, n = key
    _, pairs, adj, depth = layout()
    rng = np.random.default_rng([2026122118, w, arm, n])
    sim = deepcopy(setup(w, arm))
    prepared = []
    if arm == 1:
        for h, s in zip((0, w), angles(w), strict=True):
            state = 0 if rng.random() < s / 2 else 4
            sim.hands[h] = np.eye(5)[state]
            prepared.append(state)
    rows = []

    def visit(op):
        row, replies = sim.compare(op, rng)
        homes = sim.actors(op)
        mask = sum(int(r["answer"] == "ready") << i for i, r in enumerate(replies[: len(homes)]))
        rows.append(
            [
                KINDS.index(op.kind),
                op.index,
                op.choice,
                mask,
                row["before"]["reserve2"],
                row["outcome"],
                [int(r["answer"]) for r in replies[len(homes) :]],
            ]
        )
        return row["outcome"]

    index = pairs.index((0, w))
    if arm == 0:
        while visit(law.Opportunity("load", index, 0)) == "waiting":
            pass
        assert rows[-1][5] == "strict"
    while visit(law.Opportunity("reserve", index, 1)) == "waiting":
        pass
    assert rows[-1][5] == "transferred"
    assert np.max(abs(graph_cycles(sim))) <= 1 and sim.reserve2[0] == 8
    cut = len(rows)
    pending = {1, 6}
    while pending:
        op = law.proposal(rng, sim)
        visit(op)
        pending.difference_update(sim.actors(op))
    assert law.sphere._consent(sim.load, np.array(adj).T, depth) == 0
    bank = [{i} for i in range(20)]
    for _ in range(depth):
        bank = [s.union(*(bank[j] for j in adj[i])) for i, s in enumerate(bank)]
    assert all(len(s) == 20 for s in bank)
    return [prepared, cut, rows]


def graph_cycles(sim):
    return sim.cycles.T @ sim.electric


def verify_turn(w):
    # Independently sum every outcome of the actual strict instrument.
    sim = setup(w, 0)
    op = law.Opportunity("load", layout()[1].index((0, w)), 0)
    branches, _ = pair_branches(sim, op)
    vec = np.kron(sim.hands[0], sim.hands[w])
    joint = np.zeros((5, 5))
    for branch, matrix in branches.items():
        if branch[:2] == (0, 0):
            joint += abs((matrix @ vec).reshape(5, 5)) ** 2
    joint /= joint.sum()
    a, b = angles(w)
    expected = np.outer([a / 2, 0, 0, a / 2, 1 - a], [b / 2, 0, 0, b / 2, 1 - b])
    np.testing.assert_allclose(joint, expected, rtol=0, atol=2e-13)
    return b


def tail(n, k, p):
    return sum(comb(n, j) * p**j * (1 - p) ** (n - j) for j in range(k, n + 1))


def keys():
    return product((1, 6), range(3), range(N))


def read(raw):
    from .archive import layout as addresses

    contacts = addresses()[2]
    rates = {w: verify_turn(w) for w in (1, 6)}
    p = exp((law.GAMMA - 3) / 16)
    counts = {(w, arm): [0, 0, 0] for w in rates for arm in range(3)}
    for (w, arm, _), (_, cut, rows) in zip(keys(), json.loads(raw), strict=True):
        assert rows[cut - 1][5] == "transferred"
        first = {}
        for k, i, j, m, q, _, _ in rows[cut:]:
            for slot, h in enumerate(contacts[k, i, j]):
                if h in (1, 6) and h not in first:
                    assert q[slot] == 6
                    first[h] = (m >> slot) & 1
        a, b = first[w], first[7 - w]
        counts[w, arm][0] += a
        counts[w, arm][1] += b
        counts[w, arm][2] += a * b
    results = {}
    for (w, arm), (a, b, ab) in counts.items():
        forecast = p * (1 - rates[w] * (1 - exp(-law.GAMMA / 16)) / 2) if arm != 2 else p
        tails = [
            tail(N, x, r) for x, r in ((a, forecast), (N - a, 1 - forecast), (b, p), (N - b, 1 - p))
        ]
        results[f"{w}-{arm}"] = dict(
            at_writer=a,
            other=b,
            both=ab,
            predicted=forecast,
            other_prediction=p,
            smallest_tail=min(tails),
        )
    tests = []
    for arm in range(3):
        a, b, ab = map(sum, zip(counts[1, arm], counts[6, arm]))
        tests.append(
            dict(writer_only=a - ab, other_only=b - ab, one_sided=tail(a + b - 2 * ab, b - ab, 0.5))
        )
    return dict(raw_sha256=sha256(raw).hexdigest(), arms=results, discordance=tests)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the custody checks")
    if "--generate" in sys.argv:
        with ProcessPoolExecutor(max_workers=8) as pool:
            raw = encode(list(pool.map(one, keys(), chunksize=12)))
        if not DATA.exists():
            DATA.write_bytes(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(DATA.read_bytes())
    print(json.dumps(read(gzip.decompress(DATA.read_bytes())), indent=2))
