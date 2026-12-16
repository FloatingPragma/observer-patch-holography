"""Independent primary and release copies of four bounded Collider preparations."""

from hashlib import sha256
from math import log, sqrt

import networkx as nx
import numpy as np

from ....reciprocal_seam_v4.dynamics import PHASE_DENOMINATOR, RATE
from ... import dynamics as law
from ... import spheres
from ...cloud import archive
from . import decode

TRIALS = 2**36
RISK = 1e-9
RADIUS = sqrt(log(2/RISK)/(2*TRIALS))+2e-11


def guide(level):
    board = spheres.preparation(level)
    pin = spheres.PINS["levels"][str(level)]
    inputs = archive.read_verified("inputs.json", archive.INPUTS)["preparation"][f"level{level}"]
    if (inputs["archive_sha256"] != pin["archive"] or
            inputs["reference_manifest_sha256"] != pin["manifest"] or
            inputs["seed"] != spheres.PINS["seed"]):
        raise ValueError("Check production source")
    for key, path, dtype in (("neighbors", "neighbors.u32", "<u4"),
                             ("mouths", "ports.u8", "u1"), ("reverse", "reverse.u8", "u1")):
        raw = board[key].astype(dtype).tobytes()
        if sha256(raw).hexdigest() != inputs["wiring"][path]["sha256"]:
            raise ValueError("Production wiring mismatch")
    ranks = np.ascontiguousarray(board["primary_rows"][:, 8:14]).view("<u2")
    rank = {(i, int(j)): int(k) for i, links in enumerate(board["neighbors"])
            for j, k in zip(links, ranks[i], strict=True) if k}
    if not all(rank.get((j, i)) == v for (i, j), v in rank.items()):
        raise ValueError("Unmatched enrolment")
    graph = nx.Graph(list(rank))
    pairs = nx.bfs_edges(graph, 0, depth_limit=4, sort_neighbors=sorted)
    return tuple(sorted(pairs, key=rank.__getitem__))


def launch(edges, source, tag):
    owners = sorted({i for e in edges for i in e})
    labels = [tag if i == source else 4 for i in owners]
    offers = [(owners.index(a), owners.index(b)) for a, b in edges]
    state = law.primary(labels, offers, [0]*len(edges))
    (word, field, tape), = state
    if (list(word) != labels or any(field) or len(tape) != len(edges) or
            any((x, y) != (1, 1) for _, _, x, y, _ in tape)):
        raise ArithmeticError("Launch failed")
    return law.Sector(edges, dict(zip(owners, word, strict=True)), field), state


def scans(edges, tag, stops=8, *, field=True):
    """Stop independent copies at the receiver's kth local encounter."""
    graph = nx.Graph(list(edges))
    leaves = sorted(v for v in graph if graph.degree(v) == 1)
    records = {}
    for a in leaves:
        sector, _ = launch(edges, a, tag)
        if not field:
            sector.electric[:] = 0  # Control with unchanged exchanges, links and alphabet.
        clock = {v: i for i, layer in enumerate(sector.layers)
                 for e in layer for v in edges[e] if v in leaves}
        for b in leaves:
            if b == a:
                continue
            slot = sector.owners.index(b)
            record = []
            for t in range(stops):
                stop = t*len(sector.layers)+clock[b]+1
                outcomes = sector.distribution(stop)
                record.append(sum(p for word, p in outcomes.items() if word[slot] == tag))
            records[a, b] = np.array(record)
    return records


def measure(level, tag, records):
    result = {}
    for (a, b), probabilities in records.items():
        rng = np.random.default_rng([spheres.PINS["seed"], level, tag, a, b])
        rates = rng.binomial(TRIALS, probabilities)/TRIALS
        if np.max(abs(rates-probabilities)) > RADIUS:
            raise ArithmeticError("Outside the simultaneous frequency intervals")
        resolved = np.flatnonzero(rates > RADIUS)
        if not len(resolved):
            raise ArithmeticError(f"Unresolved receiver {a} to {b}")
        k = int(resolved[0])
        result[a, b] = k+1, rates[k]
    return result


def calibration(tag):
    return decode.exchange(RATE, int(law.Q[tag])**2/PHASE_DENOMINATOR)


def check(level):
    edges = guide(level)
    pilot = measure(level, 1, scans(edges, 1))
    first = {p: k for p, (k, _) in pilot.items()}
    tree, leaves = decode.reconstruct(first)
    forecast = decode.predict(first, calibration(5))
    observed = measure(level, 5, scans(edges, 5))
    errors = []
    for p, (ordinal, rate) in observed.items():
        if first[p] != ordinal or abs(rate-forecast[p]) > RADIUS:
            raise ArithmeticError("Missed lower prediction")
        errors.append(abs(rate-forecast[p]))
    # Validation only. Compare the hidden tree and the reversed schedule.
    guide_graph = nx.Graph(list(edges))
    actual = {tuple(nx.shortest_path_length(guide_graph, v, a) for a in leaves)
              for v in guide_graph}
    if set(tree) != actual or len(tree) != len(guide_graph):
        raise ArithmeticError("Hidden tree mismatch")
    reverse = scans(edges[::-1], 5)
    for (a, b), rates in reverse.items():
        i = first[b, a]-1
        if np.any(rates[:i] > 2e-11) or abs(rates[i]-forecast[b, a]) > 2e-11:
            raise ArithmeticError("Reversal mismatch")
    return dict(level=level, leaves=tuple(leaves), owners=len(tree), held=len(observed),
                diameter=nx.diameter(tree), smallest=min(forecast.values()),
                max_error=max(errors), latest=max(first.values()))


def ambiguous():
    path = [(i, i+1) for i in range(4)]
    return [scans(tuple(path[j] for j in order), 5)
            for order in ((0, 1, 3, 2), (0, 2, 1, 3))]


if __name__ == "__main__":
    print(calibration(1), calibration(5), RADIUS)
    for size in range(1, 5):
        print(check(size), flush=True)
    print(ambiguous())
