"""Compile a prescribed family of integer circulations into native full exchanges."""

import argparse
import hashlib
import json
from functools import lru_cache
from itertools import pairwise, product
from pathlib import Path

import networkx as nx
import numpy as np

from ....electric import CHARGE_THIRDS as Q
from ....particles.standard_model.quark_flavour.measure import columns
from ....particles.standard_model.quark_flavour.measure import words as colour_words
from ...row_12.production_current.measure import OLD, PROBE, TIPS
from ..released_field.complete_sphere import MANIFESTS, enrollment, require
from ..weak_partner_binding.measure import Calendar

HERE = Path(__file__).resolve().parent
BLANK = 1


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def native_columns(ldc):
    source = columns(ldc)
    for a, b in product(range(7), repeat=2):
        (t,) = source["exchange"][a][b]
        require(
            (
                t["left"],
                t["right"],
                t["amplitudeHalves"],
                t["collar"],
                t["coin"],
                t["changeThirds"],
            )
            == (b, a, 2, None, None, Q[b] - Q[a]),
            "Exchange, phase, flag or orientation",
        )
    require(Q[0] == 0 and Q[4] == 0 and Q[5] == Q[6] == -3, "Stock calibration")
    return source


def plan(graph, edges, current, root, sites=OLD):
    """No preparation labels enter either the tree choice or the words."""
    order = {e: i for i, e in enumerate(edges)}
    tree = nx.bfs_tree(graph, root, sort_neighbors=sorted).to_undirected()
    chords = [(i, a, b) for i, (a, b) in enumerate(edges) if not tree.has_edge(a, b)]
    require(nx.is_tree(tree) and len(chords) == 26, "Cycle basis")

    @lru_cache(None)
    def transpose(a, b):
        path = nx.shortest_path(tree, a, b)
        legs = bytes(order[tuple(sorted(e))] for e in pairwise(path))
        return legs + legs[:-1][::-1]

    @lru_cache(None)
    def motif(u, i, a, b):
        # The next chord swap adds q_b-q_a in the orientation a -> b.
        # Moving u to b takes the known vacancy to u when b is its address.
        v = u if b == BLANK else BLANK
        place = transpose(u, b) + transpose(v, a)
        lap = bytes([i]) + transpose(a, b)
        return place, lap

    total = 0
    steps = []
    for slot in current:
        instructions = []
        for u, coeff in zip(sites, slot, strict=True):
            for i, a, b in chords:
                k = int(coeff[i])
                if not k:
                    continue
                place, lap = motif(u, i, a, b) if k > 0 else motif(u, i, b, a)
                instructions.append((place, lap, abs(k)))
                total += 2 * len(place) + len(lap) * abs(k)
        steps.append(instructions)
    return total, root, chords, steps


def symbolic(edges, n, word):
    """Use an independent variable per initial stock, including the blank."""
    stocks = list(range(n))
    coeff = np.zeros((len(edges), n), dtype=np.int64)
    for i in word:
        a, b = edges[i]
        x, y = stocks[a], stocks[b]
        coeff[i, x] -= 1
        coeff[i, y] += 1
        stocks[a], stocks[b] = y, x
    require(stocks == list(range(n)), "Returned every stock by identity")
    return coeff


def expected(slot, n):
    coeff = np.zeros((slot.shape[1], n), dtype=np.int64)
    coeff[:, OLD] = slot.T
    coeff[:, BLANK] = -slot.sum(axis=0)
    return coeff


def check_inventory(n, observed, current):
    """Openings and the 2 x 3 x 27 charge histories, with both probe signs."""
    q = np.zeros(n, dtype=np.int64)
    q[list(OLD)] = 1
    initial = q.copy()
    initial[[0, 4, 9]] = [Q[6], Q[0], Q[6]]
    histories = []
    for p, minority, positions in product(
        (4, 5), range(3), product(range(3), repeat=3)
    ):
        final = q.copy()
        final[PROBE] = Q[p]
        for i, j in enumerate(positions):
            final[OLD[3 * i + j]] = Q[p if i == minority else 9 - p]
        histories.append(final)
    series = np.asarray(histories)
    require(
        np.all(series.sum(axis=1) == 0) and len(np.unique(series, axis=0)) == 162,
        "Distinct neutral inventories",
    )
    require(
        np.array_equal(
            observed @ initial, current.transpose(0, 2, 1) @ initial[list(OLD)]
        )
        and np.array_equal(
            observed @ series.T, current.transpose(0, 2, 1) @ series[:, OLD].T
        ),
        "Initial and final programme currents",
    )
    filled = initial.copy()
    filled[BLANK] = Q[5]
    mismatch = observed @ (filled - initial)
    require(
        np.array_equal(mismatch, -Q[5] * current.sum(axis=1)) and np.any(mismatch),
        "Vacancy control",
    )
    return {
        "distinct_closing_charge_histories": len(series),
        "wrong_blank_mismatched_slot_seams": int(np.count_nonzero(mismatch)),
        "wrong_blank_largest_raw_error": int(np.max(np.abs(mismatch))),
    }


def replay_columns(edges, words, control, native, n, current):
    """Apply the Collider's exact output, including its field column, at every booking."""
    table = native["exchange"]
    start = [0] * n
    start[0] = start[9] = 6
    for v, label in zip(TIPS, next(colour_words()), strict=True):
        start[v] = label
    arms = [start]
    for p in (4, 5):
        stock = start.copy()
        stock[0], stock[4], stock[9], stock[PROBE] = 9 - p, p, 9 - p, p
        for a, b in [(0, 3), (4, 8), (9, 6)]:
            stock[a], stock[b] = stock[b], stock[a]
        arms.append(stock)

    def book(home, word):
        stocks = home.copy()
        delta = [0] * len(edges)
        for i in word:
            a, b = edges[i]
            (term,) = table[stocks[a]][stocks[b]]
            stocks[a], stocks[b] = term["left"], term["right"]
            delta[i] += term["changeThirds"]
        require(stocks == home, "Native stock return")
        return np.asarray(delta)

    results = []
    for j, arm in enumerate(arms):
        sign = -1 if j == 0 else 1
        data = []
        for t in range(len(words))[::sign]:
            delta = book(arm, words[t][::sign])
            target = sign * (np.array([Q[arm[u]] for u in OLD]) @ current[t])
            require(np.array_equal(delta, target), "Collider return current")
            data.append(delta.tolist())
        results.append(
            {
                "source": [arm[v] for v in (*OLD, PROBE)],
                "increasing_slot_order": sign == 1,
                "increments_sha256": sha(
                    json.dumps(data, separators=(",", ":")).encode()
                ),
            }
        )
    changed = book(arms[1], control) - book(arms[1], words[0])
    require(np.any(changed), "Occupied signal resolves lost cycle")
    return {
        "column_replays": results,
        "changed_control_seams": [
            [a, b, int(x)] for (a, b), x in zip(edges, changed, strict=True) if x
        ],
    }


def run(archive, ldc):
    graph = enrollment(archive)
    chart = Calendar(graph, archive)
    native = native_columns(ldc)
    edges = sorted(graph.edges)
    require(all(a < b for a, b in edges) and len(edges) == 105, "Facing conventions")
    n = len(graph)
    raw = (HERE / "impulses.json").read_bytes()
    source = json.loads(raw)
    require(tuple(source["sites"]) == OLD and BLANK not in (*OLD, PROBE), "Source IDs")
    f = np.asarray(source["impulses"])
    require(
        f.shape == (11, 9, 27)
        and f.dtype.kind == "i"
        and np.max(np.abs(f.astype(object))) < 10**7,
        "Impulse domain",
    )
    require(np.all(f[:, :, -1] == 0), "Reference face")
    current = f @ chart.C.T
    require(not np.any(current @ chart.D.T), "Requested circulation")
    # Pick a tree by the total number of bookings, including all approaches.
    total, root, chords, steps = min(
        (plan(graph, edges, current, r) for r in range(n)), key=lambda p: p[:2]
    )
    readings = []
    words = []
    observed = []
    for t, (slot, instructions) in enumerate(zip(current, steps, strict=True)):
        word = b"".join(enter + lap * k + enter[::-1] for enter, lap, k in instructions)
        coeff = symbolic(edges, n, word)
        require(np.array_equal(coeff, expected(slot, n)), "Signed impulse")
        require(
            np.array_equal(symbolic(edges, n, word[::-1]), -coeff), "Opposite impulse"
        )
        words.append(word)
        observed.append(coeff)
        readings.append(
            {
                "slot": t,
                "motifs": len(instructions),
                "laps": sum(k for _, _, k in instructions),
                "exchanges": len(word),
                "edge_bytes_sha256": sha(word),
                "reverse_edge_bytes_sha256": sha(word[::-1]),
            }
        )
    joined = b"".join(words)
    require(len(joined) == total, "Programme cost")
    # Replace only the first return by a second use of its chord. Stock
    # permutation agrees. The controlled electric record loses one cycle.
    place, lap, _ = steps[0][0]
    j = len(place)
    control = words[0][:j] + lap[:1] * 2 + words[0][j + len(lap) :]
    difference = symbolic(edges, n, control) - observed[0]
    require(np.count_nonzero(difference[:, OLD]) > 0, "Charge-resolving route")
    counts = [0] * n
    for i in joined:
        a, b = edges[i]
        counts[a] += 1
        counts[b] += 1
    return {
        "release": "20261203-electric-seams-v1",
        "level1_manifest_sha256": MANIFESTS["level1"],
        "sphere_sha256": chart.digest,
        "wasm_sha256": native["wasm_sha256"],
        "reader_sha256": native["reader_sha256"],
        "impulses_sha256": sha(raw),
        "source_sites": OLD,
        "known_vacancy": BLANK,
        "native_exchange_columns": 49,
        "owners": n,
        "seams": len(edges),
        "bfs_root": root,
        "chords": [[a, b] for i, a, b in chords],
        "per_half_motifs": sum(row["motifs"] for row in readings),
        "per_half_laps": sum(row["laps"] for row in readings),
        "per_half_exchanges": total,
        "total_cycle_exchanges": 2 * total,
        "per_half_most_bookings": max(counts),
        "busiest_owner": counts.index(max(counts)),
        "post_service_forward": readings,
        "post_service_edge_bytes_sha256": sha(joined),
        "pre_service_edge_bytes_sha256": sha(joined[::-1]),
        "control_identical_stock_permutation": True,
        "control_lost_cycle_edges": int(np.any(difference, axis=1).sum()),
        **replay_columns(edges, words, control, native, n, current),
        **check_inventory(n, np.asarray(observed), current),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.archive, args.ldc)
    body = json.dumps(result, indent=2) + "\n"
    target = HERE / "cycles.json"
    if args.write:
        target.write_text(body)
    else:
        require(body == target.read_text(), "Changed cycle receipt")
    print(result["per_half_exchanges"], result["total_cycle_exchanges"])
