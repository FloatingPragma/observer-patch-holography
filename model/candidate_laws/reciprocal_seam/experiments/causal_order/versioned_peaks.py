"""Enumerate the complete schedule space of the versioned protocol on a native motif."""
import argparse
from collections import defaultdict, deque
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import networkx as nx

from versioned_repair import ARM, pilot, run


def check(value, message):
    if not value:
        raise ValueError(message)


def choose_patch(ports):
    # A six-cycle tests duplicate shortest routes. The extra leaf supplies a
    # different eccentricity and a strict case for using a neighbour's seal.
    graph = nx.Graph((a, b) for a, row in enumerate(ports) for _, b in row)
    for start in sorted(graph):
        paths = [[start]]
        while paths:
            path = paths.pop()
            if len(path) < 6:
                paths.extend(path + [b] for b in sorted(graph[path[-1]], reverse=True)
                             if b > start and b not in path)
                continue
            if not graph.has_edge(path[-1], start) or graph.subgraph(path).number_of_edges() != 6:
                continue
            for a in sorted(path):
                for b in sorted(set(graph[a]) - set(path)):
                    if len(set(graph[b]) & set(path)) == 1:
                        return path, b
    raise ValueError("No enrolled six-cycle with a one-edge leaf")


@dataclass(frozen=True)
class Receipt:
    known: tuple
    added: tuple
    # One native author, observed load, port, peer and delivering version per new fact.
    suppliers: tuple
    seal: bool = False


def analyze():
    original, values, audit = pilot()
    cycle, leaf = choose_patch(original)
    homes = sorted([*cycle, leaf])
    local_id = {a: i for i, a in enumerate(homes)}
    ports = [[(slot, local_id[b]) for slot, b in original[a] if b in local_id] for a in homes]
    n = len(homes)
    graph = nx.Graph((i, b) for i, row in enumerate(ports) for _, b in row)
    distance = dict(nx.all_pairs_shortest_path_length(graph))
    ecc = tuple(max(d.values()) for _, d in sorted(distance.items()))
    terminal = tuple(e + 1 for e in ecc)
    initial = (0,) * n
    boundary = tuple(values[a] for a in homes), tuple(tuple(row) for row in ports)
    witness = {}

    def by_distance(i, r):
        ball = tuple(sorted((homes[v], values[homes[v]]) for v, d in distance[i].items() if d <= r))
        shell = tuple(sorted((homes[v], values[homes[v]]) for v, d in distance[i].items() if d == r))
        chosen = []
        if r:
            for v, value in shell:
                slot, peer = min((slot, k) for slot, k in ports[i] if distance[k][local_id[v]] == r - 1)
                chosen.append((v, value, slot, homes[peer], r - 1))
        return Receipt(ball, shell, tuple(chosen), r == terminal[i])

    for i in range(n):
        witness[i, 0] = by_distance(i, 0)

    def enabled(state, i):
        # After a seal, the owner's immutable last nonempty version satisfies
        # later requests. Waiting for an unapplied event is not an accepted step.
        return state[i] < terminal[i] and all(
            state[j] >= state[i] or state[j] == terminal[j] for _, j in ports[i])

    def fire(state, i):
        check(enabled(state, i), "Invalid appointment")
        r = state[i] + 1
        prior = dict(witness[i, r - 1].known)
        known = dict(prior)
        suppliers = {}
        for slot, j in ports[i]:
            at = min(r - 1, state[j], ecc[j])
            check(at == r - 1 or state[j] == terminal[j], "Read missing its exact version or stable seal")
            for origin, value in witness[j, at].known:
                if origin not in known:
                    suppliers[origin] = (origin, value, slot, homes[j], at)
                    known[origin] = value
                else:
                    check(known[origin] == value, "Disagreement on immutable primary fact")
        additions = tuple(sorted((a, v) for a, v in known.items() if a not in prior))
        receipt = Receipt(tuple(sorted(known.items())), additions,
                          tuple(suppliers[a] for a in sorted(suppliers)), not additions)
        check(receipt == by_distance(i, r), "Receipt differs from the independent shortest-path oracle")
        check(receipt == witness.setdefault((i, r), receipt), "Different schedules signed different journals")
        next_state = tuple(v + int(j == i) for j, v in enumerate(state))
        return next_state, receipt

    pending, reached = deque([initial]), {initial}
    schedules = defaultdict(int, {initial: 1})
    transitions = peaks = terminal_states = complete_before_seal = stable_fallbacks = 0
    peak_example = None
    while pending:
        state = pending.popleft()
        ready = [i for i in range(n) if enabled(state, i)]
        all_delivered = all(len(witness[i, min(s, ecc[i])].known) == n for i, s in enumerate(state))
        consistent = all_delivered and state == terminal
        check(consistent == (not ready), "Terminal before content closure or signed completeness")
        terminal_states += int(consistent)
        complete_before_seal += int(all_delivered and not consistent)
        successors = {}
        for i in ready:
            successor, receipt = fire(state, i)
            transitions += 1
            stable_fallbacks += int(any(state[j] == terminal[j] and ecc[j] < state[i] for _, j in ports[i]))
            check(sum(terminal) - sum(successor) == sum(terminal) - sum(state) - 1, "No exact descent")
            successors[i] = successor, receipt
            schedules[successor] += schedules[state]
            if successor not in reached:
                pending.append(successor)
                reached.add(successor)
        for i, j in combinations(ready, 2):
            a, ar = successors[i]
            b, br = successors[j]
            ab, br_after = fire(a, j)
            ba, ar_after = fire(b, i)
            check(ab == ba and ar == ar_after and br == br_after, "Signed local peak failed")
            peaks += 1
            if peak_example is None and graph.has_edge(i, j):
                peak_example = {"owners": [homes[i], homes[j]], "versions": [state[i]+1, state[j]+1]}

    check(terminal_states == 1 and terminal in reached, "Wrong number of reachable normal forms")
    check(boundary == (tuple(values[a] for a in homes), tuple(tuple(row) for row in ports)), "Changed boundary")

    # Match the restricted main variant's per-owner journals and deterministic
    # delivery witnesses, including the sender version (its mask uses local IDs).
    histories, journal, _ = run(ports, [values[a] for a in homes], "ascending")
    for i, history in enumerate(histories):
        check(len(history) == ecc[i] + 1, "Main variant has a different number of owner versions")
        for r, row in enumerate(history):
            decoded = tuple(sorted((homes[v], values[homes[v]], slot, homes[peer], version)
                                   for slot, peer, version, bits in row.deliveries
                                   for v in range(n) if bits & (1 << v)))
            known = tuple((a, values[a]) for v, a in enumerate(homes) if row.known & (1 << v))
            added = tuple((a, values[a]) for v, a in enumerate(homes) if row.added & (1 << v))
            check(witness[i, r] == Receipt(known, added, decoded), "Variant journal mismatch")
    rows = [[homes[i], r, receipt.known, receipt.added, receipt.suppliers, receipt.seal]
            for (i, r), receipt in sorted(witness.items())]
    return {
        "arm": ARM, "baseline_owner_rows_sha256": audit["arms"][ARM]["row_sha256"],
        "domain": "Separate seven-owner continuation after the original 320-owner primary cut. Retained edges are the induced enrolled six-cycle plus one leaf. All exterior extension grants are withheld. The original signed home readings and primary history are preserved.",
        "cycle": cycle, "leaf": leaf, "owners": homes, "home_readings": list(boundary[0]),
        "retained_native_slots": [[(s, homes[j]) for s, j in row] for row in ports],
        "withheld_exterior_grants": sum(len(original[a]) - len(ports[i]) for i, a in enumerate(homes)),
        "owner_eccentricities": ecc, "accepted_commits_in_each_complete_history": sum(terminal),
        "reachable_prefix_states": len(reached), "direct_accepted_transitions": transitions,
        "local_two_step_peaks_closed": peaks, "terminal_states": terminal_states,
        "completed_actor_orders": str(schedules[terminal]), "adjacent_peak_example": peak_example,
        "fully_delivered_prefixes_still_awaiting_one_or_more_seals": complete_before_seal,
        "transitions_using_an_earlier_immutable_version_with_seal": stable_fallbacks,
        "signed_native_payload_journal_sha256": sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest(),
        "main_local_relabelled_journal_sha256": journal,
        "verification": "Each edge preserves enrolled topology and tagged measurements. Every new shell, value, supplying native slot, owner and writer version agrees with independent shortest paths. Forks commute in both orders with unchanged signed data. Only complete component knowledge and all seven local seals form a terminal prefix.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(analyze(), indent=2) + "\n")
