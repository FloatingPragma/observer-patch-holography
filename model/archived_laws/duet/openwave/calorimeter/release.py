"""Two pairs, unsteered Duet through both cancellations and a stable survey."""

from concurrent.futures import ProcessPoolExecutor
from functools import cache
from hashlib import sha256
from itertools import product
import gzip
import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.writer import paths, check

HERE = Path(__file__).parent
ARCHIVE = HERE / "runs.json.gz"
SEED = 202612220027
PROBES = ((6, 15), (5, 19), (8, 18), (14, 13))
KINDS = ("load", "face", "reserve")


@cache
def setup():
    graph = law.graph()
    adj = paths.graph()
    _, cycles, _ = check.layout()
    # Native contact addresses follow the mesh. The delivered graph
    # orders undirected contacts lexicographically.
    cycles = cycles[[paths.edges().index(tuple(e)) for e in graph[0].pair]]
    assert np.array_equal(abs(graph[2]), abs(cycles))
    bound = int(law.sphere._flood(adj)["latest_seal_version"])
    return graph, adj, cycles, bound


def keys():
    return product(range(len(PROBES)), (0, 1), range(3))


def one(key):
    i, flip, n = key
    x, y = PROBES[i][:: 1 - 2 * flip]
    rng = np.random.default_rng([SEED, i, flip, n])
    graph, adj, C, bound = setup()
    load = np.ones(20, int)
    load[[2, x]] = 2
    load[[0, y]] = 0
    sim = law.ExponentialRepair(load, *graph)
    # The 20-bit masks at the delivery stage track whose records have arrived.
    records = []
    left = 2
    survey = set()
    receipt = [0] * 20
    while len(survey) < 12:
        op = law.proposal(rng, sim)
        homes = sim.actors(op)
        rec, replies = sim.compare(op, rng)
        mask = 0
        for k, h in enumerate(homes):
            assert replies[k]["home"] == h and replies[k]["kind"] == "readiness"
            mask |= int(replies[k]["answer"] == "ready") << k
        # Net charge to all participating price meters in half units.
        bill = sum(rec["before"]["reserve2"]) - sum(rec["after"]["reserve2"])
        row = [KINDS.index(op.kind), op.index, op.choice, mask, bill]
        if op.kind == "face":
            c = C[sim.face_edges[op.index], op.index]
            row.append(int(c @ rec["after"]["electric"]))
        else:
            row.extend(r["answer"] for r in replies[len(homes) :])
        records.append(row)
        # Propagate the two strict receipts only through shared approvals.
        mark = 0
        if rec["outcome"] == "strict":
            left -= 1
            mark = 1 << left
        if rec["outcome"] == "released":
            survey.clear()
        if rec["outcome"] != "waiting":
            for h in homes:
                mark |= receipt[h]
            for h in homes:
                receipt[h] = mark
        if (
            not left
            and op.kind == "face"
            and abs(row[-1]) <= 2
            and all(receipt[h] == 3 for h in homes)
        ):
            survey.add(op.index)
        if len(records) > 2_000_000:
            raise RuntimeError((key, left, survey))
    assert np.max(abs(C.T @ sim.electric)) <= 2 and np.all(sim.load == 1)
    sim.budget_check()
    assert law.sphere._consent(sim.load, np.array(adj).T, bound) == 0
    bank = [1 << i for i in range(20)]
    for _ in range(bound):
        bank = [
            m | bank[a] | bank[b] | bank[c]
            for m, (a, b, c) in zip(bank, adj, strict=True)
        ]
    assert all(m == (1 << 20) - 1 for m in bank)
    print(key, len(records), sum(r[4] for r in records), flush=True)
    return json.dumps(
        records, separators=(",", ":"), default=lambda v: v.item()
    ).encode()


def generate():
    with ProcessPoolExecutor(max_workers=3) as pool:
        return b"[" + b",".join(pool.map(one, keys())) + b"]"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    if "--generate" in sys.argv:
        raw = generate()
        if not ARCHIVE.exists():
            ARCHIVE.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(ARCHIVE.read_bytes()) == raw
        print(sha256(raw).hexdigest())
