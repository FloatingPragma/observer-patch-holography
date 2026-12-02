"""Select two separated formed-pair bookings on the complete Level 2 sphere."""

import argparse
from collections import deque
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
V3 = HERE.parents[1] / "v3"
ARCHIVE = V3 / "runs/level2-seed2026120113.npz"
BIRTH = V3 / "thermal_probes/birth/results.json"
PINS = {
    ARCHIVE: "69e22fb5a43ade527d50ef049176284fe7d72ec076d74e8d7603874f1a3762e1",
    BIRTH: "89ddc1577b4198b264e4ae57decb13a8a54166062017572b7c45c68a10742310",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def enrolled_graph(graph, reverse, rows):
    adjacent = [[] for _ in graph]
    for a, peers in enumerate(graph):
        for slot, b in enumerate(peers):
            back = int(reverse[a, slot])
            require(graph[b, back] == a and reverse[b, back] == slot, "Broken reciprocal port")
            own, other = int(rows[a, 4 + slot]), int(rows[b, 4 + back])
            mirrored = (own & 0xf0) | ((own & 3) << 2) | ((own >> 2) & 3)
            enrolled = bool(rows[a, 7] & (1 << slot) and rows[b, 7] & (1 << back))
            require(other == mirrored and enrolled == (own >> 4 != 3), "Shared receipt differs")
            if enrolled:
                adjacent[a].append(int(b))
    return adjacent


def distances(adjacent, source):
    reached = {source: 0}
    pending = deque([source])
    while pending:
        here = pending.popleft()
        for peer in adjacent[here]:
            if peer not in reached:
                reached[peer] = reached[here] + 1
                pending.append(peer)
    return reached


def pilot():
    for path, expected in PINS.items():
        require(sha256(path.read_bytes()).hexdigest() == expected, f"Input digest differs: {path}")
    with np.load(ARCHIVE, allow_pickle=False) as archive:
        graph, reverse, rows, first = (archive[key] for key in
            ("neighbors", "reverse", "primary_rows", "first_receipts"))
        level, seed = int(archive["level"]), int(archive["seed"])
    adjacent = enrolled_graph(graph, reverse, rows)
    sources = np.flatnonzero((rows[:, 2] == 2) & (rows[:, 22] == 1))
    triples = []
    for source in map(int, sources):
        row = rows[source]
        held, receiver = map(int, graph[source, [row[3], row[23]]])
        if held == receiver:
            continue
        require(held in adjacent[source] and receiver in adjacent[source], "Unavailable booking")
        require(row[4 + int(row[3])] >> 4 == 1, "Missing strict repair")
        triples.append((source, held, receiver))

    # Selection sees only the enrolled geometry and formation/booking addresses.
    # Journal arrival distances give an independent check on every BFS used here.
    ranges = {}
    for station in sorted({site for triple in triples for site in triple}):
        reached = distances(adjacent, station)
        by_journal = {i: int(word) >> 4 for i, word in enumerate(first[:, station]) if word != 65535}
        require(reached == by_journal, "Enrolled distance disagrees with the origin journal")
        ranges[station] = reached
    pairs = []
    for left, right in combinations(triples, 2):
        if not set(left).isdisjoint(right) or right[0] not in ranges[left[0]]:
            continue
        pairs.append({
            "sources": [left[0], right[0]],
            "nearest_enrolled_hops": min(ranges[a][b] for a in left for b in right),
            "receiver_enrolled_hops": ranges[left[2]][right[2]],
        })
    require(pairs, "No separated pair")
    selected = min(pairs, key=lambda p: (-p["nearest_enrolled_hops"], p["sources"]))

    # Read both native copies and the separately acquired balanced-switch controls.
    board = next(x for x in json.loads(BIRTH.read_text())["complete_spheres"] if x["level"] == level)
    require(board["complete_history_digest_input"] == PINS[ARCHIVE], "Birth archive pin differs")
    records = {(b["active"], b["held"], b["third"]): b for b in board["births"]}
    require(set(triples) == records.keys(), "Independent birth census differs")
    appointments = []
    for source, held, receiver in triples:
        row = rows[source]
        raw, corrected = map(int, row[35:37])
        receiver_copy = int(rows[receiver, 37 + int(reverse[source, row[23]])])
        require(receiver_copy == 16 + 2 * (raw & 1) + (corrected & 1), "Receiver copy differs")
        require(rows[held, 45] == row[34] >> 2 and
                rows[held, 46] == (raw >> 1) + (corrected & 2), "Held copy differs")
        experiment = records[source, held, receiver]
        contacts = []
        for owner, partner in ((source, held), (held, source)):
            depths = rows[owner, 8:14:2].astype(int) + 256 * rows[owner, 9:14:2].astype(int)
            slot = list(graph[owner]).index(partner)
            rank = int(depths[slot])
            require(rank == experiment["strict_contact_dependency_rank"], "Formation rank differs")
            contacts.append([int(graph[owner, s]) for s in np.argsort(depths) if depths[s] > rank])
        require(contacts == experiment["subsequent_enrolled_other_stations_active_then_held"],
                "Subsequent contacts differ from the switch receipt")
        appointments.append({
            "source": source, "held": held, "receiver": receiver,
            "formation_rank": rank,
            "later_contact_peers_source_then_held": contacts,
            "matched_later_contact_count": sum(map(len, contacts)),
            "original_detector_axes_active_then_held": [int(row[34] & 3), int(row[34] >> 2)],
            "original_raw_corrected_joint_words": [raw, corrected],
            "replica_balanced_switch_receiver_and_held_code_charges":
                experiment["corrected_active_receiver_and_held_Q_over_e"],
        })
    return {
        "law": "Reciprocal Seam v3", "level": level, "seed": seed, "stations": len(graph),
        "input_sha256_relative_to_v3": {str(p.relative_to(V3)): h for p, h in PINS.items()},
        "mutually_enrolled_edges": sum(map(len, adjacent)) // 2,
        "original_formed_bookings_including_reunited": len(sources),
        "original_formed_bookings_to_third_stations": len(triples),
        "selection": "Among disjoint triples in a common enrolled component, maximize the shortest enrolled path between any two stations in opposite triples. Break ties by ascending source address pair.",
        "appointments": appointments, "candidate_pairs": pairs, "selected_pair": selected,
        "scope": "Each balanced switch was measured separately on a replica with both analyzers along Z. The joint four-preparation work experiment is prospective. Enrolled hops measure connectivity on this board.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = pilot()
    if args.verify:
        require(result == json.loads((HERE / "separated-bookings.json").read_text()), "Receipt differs")
        print("Verified the separated Level 2 bookings")
    else:
        print(json.dumps(result, indent=2))
