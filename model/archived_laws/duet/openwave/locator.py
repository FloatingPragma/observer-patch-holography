"""Locate a lone Duet sign and read every stabilized passage from payments."""

import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import event
from ..receipts import same
from . import locator_code as code
from .refund_probe import ledger, neighbors, routes
from .row_04 import mobile

RECEIPT = Path(__file__).with_suffix(".json")


def inverse(graph):
    """Floating point proposes witnesses. Only the integer checks carry the proof."""
    _, incidence, faces = graph
    a, b = [np.rint(60 * np.linalg.pinv(m)).astype(np.int64) for m in (incidence, faces.T)]
    assert abs(a).max() <= 19 and abs(b).max() <= 11
    np.testing.assert_array_equal(a @ incidence + b @ faces.T, 60 * np.eye(30, dtype=int))
    assert np.ptp(a, axis=1).max() == 38 and abs(b).sum(axis=1).max() == 36
    return dict(scale=60, range_bound=38, face_bound=36, edge_bound=(38 + 2 * 36) // 60)


def opening(graph, sign):
    loads = np.ones(20, int)
    loads[0] += sign
    return d.LocalRepair(loads, *graph)


def transfer(sim, i, j, sign):
    op = event(sim, sorted((i, j)), int((j < i) == (sign > 0)))
    sim.apply(op)


def pay(sim, i, j):
    op = event(sim, sorted((i, j)), int(i > j), "reserve")
    row = sim.apply(op)
    r = sim.actors(op).index(j)
    gain = row["after"]["reserve2"][r] - row["before"]["reserve2"][r]
    assert gain in (0, 1)
    return gain


def settle(sim):
    gains = []
    for _ in range(321):
        paid = 0
        for f in range(12):
            row = sim.apply(d.Opportunity("face", f, 0))
            paid += row["after"]["reserve2"][0] - row["before"]["reserve2"][0]
        if not paid:
            return gains
        gains.append(paid)
    raise AssertionError("each nonempty sweep must spend at least one field unit")


def fund(sim, paths):
    """Pool surplus along a tree then distribute three halves to every non-root."""
    tape = []
    for path in sorted(paths.values(), key=len, reverse=True):
        if len(path) > 1:
            i, j = path[-1], path[-2]
            while pay(sim, i, j):
                tape.append((i, j))
    for path in paths.values():
        for _ in range(3):
            for i, j in zip(path, path[1:]):
                assert pay(sim, i, j)
                tape.append((i, j))
    return tape


def restore(sim, tape):
    for i, j in reversed(tape):
        assert pay(sim, j, i)


def read_count(sim, adj, i, j, count):
    r = min(adj[i] - {j})
    n = sum(pay(sim, i, r) for _ in range(count))
    for _ in range(n):
        assert pay(sim, r, i)
    return n


def locate(sim, adj):
    """Price bank at 0. Pass only paid-half counts to the decoder."""
    bits, counts = [], []
    for i, j in code.fixed():
        transfer(sim, i, j, 1)
        a, b = (j, i) if j == 0 else (i, j)
        n = read_count(sim, adj, a, b, 5 if a == 0 else 4)
        moved = n != (5 if a == 0 else 3)
        if moved:
            transfer(sim, j, i, 1)
        bits.append(int(moved))
        counts.append(n)
    return code.decode(bits), counts


def scan(sim, adj, holder, sign):
    """Bank at the holder. No private load or edge enters the reconstruction."""
    paths = routes(adj, holder, set())
    x, counts = [], []
    for left, right in sim.mesh.pair.tolist():
        i, j = sorted((left, right), key=lambda h: len(paths[h]))
        path = paths[i] + [j]
        assert j not in paths[i] and len(path) <= 7
        for a, b in zip(path, path[1:]):
            transfer(sim, a, b, sign)
        n = read_count(sim, adj, i, j, 4)
        assert n in (0, 2, 4)
        counts.append(n)
        f = sign if j == left else -sign
        x.append((2 - n) // (2 * f))
        for a, b in zip(path[::-1], path[-2::-1]):
            transfer(sim, a, b, sign)
    return counts, x


def survey(sim, adj):
    paid = settle(sim)
    stable = ledger(sim)
    tape = fund(sim, routes(adj, 0, set()))
    answer, local = locate(sim, adj)
    restore(sim, tape)
    assert ledger(sim) == stable
    record = dict(released_halves=paid, locator=local, decoded=list(answer) if answer else None)
    if answer is None:
        assert np.all(sim.load == 1)
        return record
    holder, sign = answer
    tape = fund(sim, routes(adj, holder, set()))
    counts, x = scan(sim, adj, holder, sign)
    restore(sim, tape)
    assert ledger(sim) == stable
    observed = sim.divergence @ x
    predicted = np.zeros(20, int)
    predicted[holder] += sign
    predicted[0] -= sign
    np.testing.assert_array_equal(observed, predicted)
    # Independent audit only after decoding and prediction.
    assert sim.load[holder] == 1 + sign and x == sim.electric.tolist()
    return dict(record, survey=counts, recovered=x, cut_changes=observed.tolist())


def replay(graph, rows, adj):
    """Pause the archived free prefix at 0's 256th ready answer."""
    sim = opening(graph, 1)
    ticks = 0
    for kind, index, choice, mask, *_ in rows:
        op = d.Opportunity(mobile.KINDS[kind], index, choice)
        actors = sim.actors(op)
        if mask == (1 << len(actors)) - 1:
            sim.apply(op)
        if 0 in actors:
            ticks += (mask >> actors.index(0)) & 1
        if ticks == 256:
            return survey(sim, adj)
    raise AssertionError("archive ended before the specified answer")


def placements(graph, adj):
    """Calibrate every possible address and sign using reachable blank-edge prices."""
    rows = []
    for home in range(20):
        for sign in (-1, 1):
            loads = np.ones(20, int)
            loads[home] += sign
            sim = d.LocalRepair(loads, *graph)
            # Directly set the post-redistribution prices of the blank calibration.
            sim.reserve2[:] = 9
            sim.reserve2[0] += 20 * (d.INITIAL2 - 9)
            sim.check()
            before = ledger(sim)
            answer, counts = locate(sim, adj)
            assert ledger(sim) == before and answer == (home, sign)
            rows.append(counts)
    return rows


def collect():
    graph = d.graph()
    adj = neighbors(graph[0])
    raw = gzip.decompress(mobile.ARCHIVE.read_bytes())
    digest = sha256(raw).hexdigest()
    assert digest == json.loads(mobile.RECEIPT.read_text())["archive_sha256"]
    rows = json.loads(raw)
    trials = {k: replay(graph, rows[k], adj) for k in ("D", "T")}
    # One full circuit in either direction is erased by the same paying face.
    loop = [0, 1, 2, 3, 4, 0]
    erasures = []
    for path in (loop, loop[::-1]):
        sim = opening(graph, -1)
        for a, b in zip(path, path[1:]):
            transfer(sim, a, b, -1)
        erasures.append(survey(sim, adj))
    assert erasures[0] == erasures[1] and erasures[0]["released_halves"] == [10]
    assert erasures[0]["decoded"] == [0, -1]
    assert not any(erasures[0]["recovered"])
    return dict(
        certificate=inverse(graph),
        codes=code.verify(),
        calibrations=placements(graph, adj),
        empty=survey(opening(graph, 0), adj),
        erased=erasures[0],
        archive_sha256=digest,
        trials=trials,
    )


def verify():
    result = collect()
    assert same(result, json.loads(RECEIPT.read_text()))
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
