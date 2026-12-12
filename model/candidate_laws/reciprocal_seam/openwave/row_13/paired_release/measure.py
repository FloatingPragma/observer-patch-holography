"""Compare prepared and primary-written pair cuts and their release on the same archive."""

import argparse
import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path

import networkx as nx
import numpy as np

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ..recovered_constituents.measure import HERE as PARENT
from ..released_field.complete_sphere import MANIFESTS, Meter, enrollment, require

HERE = Path(__file__).resolve().parent


def witness():
    """Integer Gram matrices certify the largest product overlap on every cut."""
    eps = np.zeros((3, 3, 3), dtype=np.int64)
    for a, b, c in permutations(range(3)):
        eps[a, b, c] = 1 if (b - a) % 3 == 1 else -1
    v = np.einsum("abc,ade,bfg,chi->defghi", eps, eps, eps, eps)
    norm = int(np.vdot(v, v))
    require(norm == 48, "Ray norm")
    cuts, controls = {}, {}
    for size in (1, 2, 3):
        for left in combinations(range(6), size):
            if size == 3 and left[0]:
                continue
            right = tuple(i for i in range(6) if i not in left)
            flat = v.transpose(left + right).reshape(3**size, -1)
            gram = flat @ flat.T
            # Integer eigenvalues exhaust dimension and trace of a Hermitian matrix.
            spectrum = np.rint(np.linalg.eigvalsh(gram)).astype(int)
            roots = np.unique(spectrum)
            identity = np.eye(len(gram), dtype=np.int64)
            test = identity
            for root in roots:
                test = test @ (gram - root * identity)
            require(not np.any(test), "Exact annihilating polynomial")
            # Multiplicities by exact power sums through the Vandermonde order.
            for power in range(len(roots)):
                require(
                    np.trace(np.linalg.matrix_power(gram, power))
                    == np.sum(spectrum**power),
                    "Gram multiplicities",
                )
            cuts[str(left)] = {
                str(F(int(x), norm)): int(np.sum(spectrum == x)) for x in roots
            }
            if size == 3:
                overlap = int(eps.ravel() @ flat @ eps.ravel())
                controls[str(left)] = str(F(overlap**2, 36 * norm))
    maximum = max(F(x) for partition in cuts.values() for x in partition)
    require(len(cuts) == 31, "All unlabelled bipartitions")
    return {
        "squared_schmidt_coefficients_by_multiplicity": cuts,
        "worst_independent_cut": str(maximum),
        "independent_three_colour_singlets": controls,
        "same_six_tip_ray": "1",
        "dephased_at_six_tips": str(F(int((v**4).sum()), norm**2)),
    }


def templates(graph, pack, native):
    for key, arm in native.items():
        centres = arm["mother_observers"]
        pairs = arm["retained_colour_pairs"]
        missing = [
            next(iter(set(graph[i]) - set(p)))
            for i, p in zip(centres, pairs, strict=True)
        ]
        yield key, centres, missing
    for triple in combinations(sorted(pack["centres"]), 3):
        for missing in product(*(sorted(graph[c]) for c in triple)):
            aperture = set.union(*({c, *graph[c]} for c in triple)) - set(missing)
            if nx.is_connected(graph.subgraph(aperture)):
                yield "first_connected", list(triple), list(missing)
                return
    raise ValueError("No connected template")


def potential(m, q):
    return [F(int(t), m.den) for t in m.exact @ np.array(q, dtype=object)]


def charges(stocks):
    return [CHARGE_THIRDS[v] for v in stocks]


def minimum(m, q):
    require(sum(q) == 0, "Balanced sources")
    p = potential(m, q)
    return sum(x * y for x, y in zip(q, p, strict=True)) / 18


def gradient(graph, m, q):
    p = potential(m, q)
    return {(a, b): p[a] - p[b] for a in graph for b in graph[a]}


def read(graph, centres, pairs, field):
    cuts = []
    for c, pair in zip(centres, pairs, strict=True):
        region = {c, *pair}
        total = sum(field[i, j] for i in region for j in graph[i] if j not in region)
        require(total in (-1, 2), "Facing charge")
        cuts.append(int(total))
    return cuts


def report_field(graph, m, stocks, field, null_sites):
    q = charges(stocks)
    require(all(sum(field[a, b] for b in graph[a]) == q[a] for a in graph), "Gauss")
    require(all(field[a, b] == -field[b, a] for a, b in graph.edges), "Facing signs")
    work = sum(field[e] ** 2 for e in graph.edges) / 18
    k = q.count(-3)
    boundary = {(a, b) for a, b in field if q[a] != -3 and q[b] == -3}
    residual = [
        q[a] - sum(int((a, b) in boundary) - int((b, a) in boundary) for b in graph[a])
        for a in graph
    ]
    require(all(q[t] == 0 and residual[t] <= -1 for t in null_sites), "Vacant or upper")
    discrepancy = sum(v**2 for v in residual)
    require(sum(residual) == 0 and discrepancy >= 2 * len(null_sites), "Mismatch")
    floor = F(k, 6) + F(3 * k - len(boundary), 18) + F(discrepancy, 108)
    stationary = minimum(m, q)
    require(work >= stationary >= floor, "Strict screening bound")
    return {
        "lower_count": k,
        "unused_capacity": 3 * k - len(boundary),
        "adjacent_neutral_sites": sorted(null_sites),
        "mismatch_squared": discrepancy,
        "strict_bound": str(floor),
        "minimum": str(stationary),
        "released": str(work),
    }


def intervention(graph, m, stocks, field, mobile, *, stationary):
    # A single native full exchange. External controls never move.
    q = charges(stocks)
    p = potential(m, q)
    moves = []
    for a, b in sorted(graph.edges):
        if a not in mobile and b not in mobile:
            continue
        if (a not in mobile and stocks[a]) or (b not in mobile and stocks[b]):
            continue
        term = swap_term(stocks[a], stocks[b], field[a, b])
        d = term.flux - field[a, b]
        if not d:
            continue
        require(d == q[b] - q[a], "Native exchange current")
        instant = (term.flux**2 - field[a, b] ** 2) / 18
        resistance = F(int(m.exact[a, a] + m.exact[b, b] - 2 * m.exact[a, b]), m.den)
        relaxed = (2 * d * (p[a] - p[b]) + d * d * resistance) / 18
        require(not stationary or instant >= relaxed, "Projection cannot increase work")
        moves.append((instant, relaxed, a, b, int(d)))
    if not moves:
        return {"moves": 0}
    instant, relaxed, a, b, d = min(moves)
    relaxed_best, c, e = min((v[1], v[2], v[3]) for v in moves)
    return {
        "moves": len(moves),
        "negative": sum(x[0] < 0 for x in moves),
        "neutral": sum(x[0] == 0 for x in moves),
        "least_change": str(instant),
        "seam": [a, b],
        "current": d,
        "same_move_reprepared": str(relaxed),
        "least_change_between_minima": str(relaxed_best),
        "reprepared_seam": [c, e],
    }


def rearrange(graph, m, stocks, tips, core):
    """A colour relocation to a vacancy, holding every other stock fixed."""
    q = charges(stocks)
    p = potential(m, q)
    choices = {}
    for a in tips:
        for b in graph:
            if stocks[b]:
                continue
            resistance = F(
                int(m.exact[a, a] + m.exact[b, b] - 2 * m.exact[a, b]), m.den
            )
            difference = (2 * (p[b] - p[a]) + resistance) / 18
            occupied = (set(tips) | set(core) | {b}) - {a}
            if nx.is_connected(graph.subgraph(occupied)):
                continue
            # Two triplets with no shared seam. Keep the split for an independent trial.
            moved = tuple(b if i == a else i for i in tips)
            splits = []
            for v, w in combinations(moved[1:], 2):
                left = (moved[0], v, w)
                if all(i not in graph[j] for i in left for j in set(moved) - set(left)):
                    splits.append(left)
            if splits:
                choices[(a, b)] = (difference, moved, min(splits))
    if not choices:
        return None
    (a, b), (delta, moved, left) = min(choices.items(), key=lambda z: (z[1], z[0]))
    newq = q.copy()
    newq[a], newq[b] = q[b], q[a]
    require(delta == minimum(m, newq) - minimum(m, q), "Full moved work")
    return {
        "from": a,
        "to": b,
        "change_between_minima": str(delta),
        "independent_triplets": [left, sorted(set(moved) - set(left))],
        "disconnected_core_and_six": True,
    }


def prepare(graph, pack, centres, missing):
    stocks = [0] * len(graph)
    for c in pack["centres"]:
        stocks[c] = 5
        for pos, i in enumerate(sorted(graph[c])):
            stocks[i] = pos + 1
    pairs = [sorted(set(graph[c]) - {i}) for c, i in zip(centres, missing, strict=True)]
    for c, p in zip(centres, pairs, strict=True):
        require(set(graph[p[0]]) & set(graph[p[1]]) == {c}, "Recovered centre")
    return stocks, pairs


def written(graph, m, pack, centres, missing):
    stocks, pairs = prepare(graph, pack, centres, missing)
    tips = [i for pair in pairs for i in pair]
    shell = set(centres + tips + missing)
    exterior = [
        i for i in sorted(graph) if not stocks[i] and shell.isdisjoint(graph[i])
    ][:3]
    require(len(exterior) == 3, "Three external positive units")
    for label, i in enumerate(exterior, 1):
        stocks[i] = label
    guards = sorted({i for t in missing for i in graph[t] if not stocks[i]})
    for i in guards:
        stocks[i] = 4
    for c, t in zip(centres, missing, strict=True):
        stocks[c], stocks[t] = 0, 6
    strict = {
        (a, b) for a, b in graph.edges if len(repair_terms(stocks[a], stocks[b])) > 1
    }
    require(
        {frozenset(e) for e in strict}
        == {frozenset(e) for e in zip(centres, missing, strict=True)},
        "Strict competitors",
    )
    q = charges(stocks)
    base = gradient(graph, m, q)
    branches = [
        repair_terms(stocks[c], stocks[t], base[c, t])
        for c, t in zip(centres, missing, strict=True)
    ]
    distribution = Counter()
    for terms in product(*branches):
        weight = F(1)
        for t in terms:
            weight *= F(t.amplitude**2)
        distribution[tuple((t.left, t.right, t.flux) for t in terms)] += weight
    require(
        len(distribution) == 8 and set(distribution.values()) == {F(1, 8)},
        "Born weights",
    )
    reports = {}
    for word, weight in sorted(distribution.items()):
        out = stocks.copy()
        field = base.copy()
        nulls = []
        for c, t, (x, y, f) in zip(centres, missing, word, strict=True):
            out[c], out[t] = x, y
            field[c, t], field[t, c] = f, -f
            nulls.append(c if x == 4 else t)
        cuts = read(graph, centres, pairs, field)
        require(
            all(
                v == (2 if out[c] == 4 else -1)
                for c, v in zip(centres, cuts, strict=True)
            ),
            "Position and current",
        )
        storage = report_field(graph, m, out, field, nulls)
        moves = intervention(
            graph, m, out, field, set(centres + tips), stationary=False
        )
        stationary = gradient(graph, m, charges(out))
        reports["".join("U" if u == 2 else "D" for u in cuts)] = {
            "probability": str(weight),
            "cuts": cuts,
            "total_thirds": sum(cuts),
            "field": storage,
            "booked": moves,
            "booked_from_minimum": intervention(
                graph, m, out, stationary, set(centres + tips), stationary=True
            ),
            "independent_trial": rearrange(graph, m, out, tips, centres + missing),
        }
    return {
        "centres": centres,
        "pairs": pairs,
        "thirds": missing,
        "external": exterior,
        "neutral_guards": guards,
        "connected_apertures": nx.is_connected(graph.subgraph(centres + tips)),
        "connected_shells": nx.is_connected(graph.subgraph(shell)),
        "initial_stocks": stocks,
        "potential": [str(x) for x in potential(m, q)],
        "arms": reports,
    }


def original(graph, m, pack, key, native, centres, missing):
    stocks, pairs = prepare(graph, pack, centres, missing)
    spectator = None if key == "neutral" else min(pack["vacant_spectators"])
    tips = [i for pair in pairs for i in pair]
    for c, v, t in zip(centres, native["raw_facing_cut_sums"], missing, strict=True):
        stocks[t] = 0
        stocks[c] = 5 if v == -1 else 0
    if spectator is not None:
        stocks[spectator] = 5
    q = charges(stocks)
    field = gradient(graph, m, q)
    nulls = [t for c, t in zip(centres, missing, strict=True) if stocks[c]]
    storage = report_field(graph, m, stocks, field, nulls)
    require(
        storage["minimum"]
        == storage["released"]
        == native["absolute_free_electric_work"],
        "Original source",
    )
    require(
        read(graph, centres, pairs, field) == native["raw_facing_cut_sums"],
        "Original cuts",
    )
    return {
        "initial_stocks": stocks,
        "potential": [str(x) for x in potential(m, q)],
        "field": storage,
        "spectator": spectator,
        "booked": intervention(
            graph, m, stocks, field, set(centres + tips), stationary=True
        ),
        "independent_trial": rearrange(
            graph, m, stocks, tips, [c for c in centres if stocks[c]]
        ),
    }


def run(archive):
    graph = enrollment(archive)
    m = Meter(graph)
    sources = json.loads((PARENT / "native-detector.json").read_bytes())
    inputs = json.loads((PARENT / "readings.json").read_bytes())
    cases = {}
    for order, native in sources["sources"].items():
        pack = inputs["packings"][order]
        for name, centres, missing in templates(graph, pack, native):
            record = {"writes": written(graph, m, pack, centres, missing)}
            if name in native:
                record["original"] = original(
                    graph, m, pack, name, native[name], centres, missing
                )
            cases[f"{order}/{name}"] = record
    return {
        "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "release": inputs["release"],
        "level1_manifest_sha256": MANIFESTS["level1"],
        "witness": witness(),
        "cases": cases,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.loads(json.dumps(run(args.archive)))
    receipt = HERE / "readings.json"
    if args.write:
        receipt.write_text(json.dumps(result, indent=2) + "\n")
    else:
        require(result == json.loads(receipt.read_bytes()), "Measurements changed")
    print("Worst independent cut", result["witness"]["worst_independent_cut"])
    for name, case in result["cases"].items():
        print(name, case["writes"]["centres"], case["writes"]["connected_apertures"])
        for k, r in case["writes"]["arms"].items():
            print(
                k,
                *[
                    round(float(F(r[kind]["least_change"])), 5)
                    for kind in ("booked", "booked_from_minimum")
                ],
                round(float(F(r["independent_trial"]["change_between_minima"])), 5),
            )
