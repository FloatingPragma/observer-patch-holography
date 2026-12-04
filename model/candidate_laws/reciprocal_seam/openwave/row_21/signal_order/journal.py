"""Vary an observer's published snapshot and compare all later origin receipts."""

import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path

from ....experiments.causal_order import versioned_repair as native
from ...receipts import matches
from . import chart


HERE = Path(__file__).resolve().parent
OUT = HERE / "journal.json"
STOP = 6
SENDER = (1597151117, 2)
RECEIVER = (1597151114, 3)


def window(record=None):
    rows = chart.load_chart(record)
    receipts = chart.first_receipts(record)
    depth = {o: v for o, (v, _, _) in receipts.items()}
    graph, loads = {}, {}
    for o in depth:
        row = rows[o]
        peers = {s: p for s, p in enumerate(row["neighbors"]) if row["ranks"][s] is not None}
        if depth[o] < STOP and set(peers.values()) - depth.keys():
            raise ValueError("An interior consultation needs a missing supplier")
        graph[o] = {s: p for s, p in peers.items() if p in depth}
        loads[o] = bytes.fromhex(row["native_hex"])[0]
    return graph, loads, depth


def replay(graph, loads, depth, *, write=None, mute=None):
    """Literal immutable previous-version reads; the optional interventions apply once."""
    catalogues, ingress = {}, {}
    for v in range(STOP+1):
        for owner, radius in depth.items():
            if radius+v > STOP:
                continue
            event = owner, v
            if v == 0:
                facts, slots = {owner: loads[owner]}, {owner: 3}
            else:
                facts, slots = catalogues[owner, v-1].copy(), {}
                for slot, peer in sorted(graph[owner].items()):
                    if mute == (event, slot):
                        continue
                    for origin, value in catalogues[peer, v-1].items():
                        if origin not in facts:
                            facts[origin] = value
                            slots[origin] = slot
            if write is not None and event == write[0]:
                facts.update(write[1])
            catalogues[event], ingress[event] = facts, slots
    return catalogues, ingress


def check_native(graph, loads, depth, catalogues, ingress):
    """Run the candidate's asynchronous kernel over the enclosing enrolled ball."""
    owners = sorted(graph)
    index = {o: i for i, o in enumerate(owners)}
    ports = [[(s, index[p]) for s, p in sorted(graph[o].items())] for o in owners]
    history, _, _ = native.run(ports, [loads[o] for o in owners], "descending", reference_digest=False)
    for (o, v), facts in catalogues.items():
        snapshot = history[index[o]][v]
        words = {owners[i]: native.read(snapshot, i) for i in native.indices(snapshot.known)}
        slots = {owners[i]: slot for slot, _, _, mask in snapshot.deliveries for i in native.indices(mask)}
        if facts != words or ingress[o, v] != (slots if v else {o: 3}):
            raise ValueError("Versioned repair disagrees with a material reading or first ingress")
    peer_lists = {o: tuple(peers.items()) for o, peers in graph.items()}
    distances = {address: native.distances(peer_lists, address) for address in depth}
    if distances[chart.CENTRE] != depth:
        raise ValueError("Measured central arrival versions differ from enrolled route lengths")
    return distances


def productive_ancestors(graph, ingress):
    parents, ancestry = {}, {}
    for (o, v), slots in sorted(ingress.items(), key=lambda item: (item[0][1], item[0][0])):
        event = o, v
        prior = ({(o, v-1)} | {(graph[o][s], v-1) for s in slots.values()}) if v else set()
        parents[event] = prior
        ancestry[event] = {event}.union(*(ancestry[p] for p in prior))
    return parents, ancestry


def supplier_paths(graph, catalogues, ingress, receiver):
    """Trace each actual fact separately, using the recorded slot of its first copy."""
    routes = {}
    for origin in catalogues[receiver]:
        o, v = receiver
        path = {(o, v)}
        while v:
            slot = ingress[o, v].get(origin)
            if slot is not None:
                o = graph[o][slot]
            v -= 1
            path.add((o, v))
        if o != origin:
            raise ValueError("A copied load does not trace back to its preparation")
        routes[origin] = path
    return routes


def disputed_gateway(graph, loads, depth, base, ingress, marker, code):
    a, t = SENDER
    b, u = RECEIVER
    slot = next(s for s, peer in graph[b].items() if peer == a)
    muted, muted_slots = replay(graph, loads, depth, mute=(RECEIVER, slot))
    if muted != base or muted_slots != ingress:
        raise ValueError("The disputed consultation supplies a baseline origin")
    # This is the final enrolled slot. Its six addressed words can be withheld,
    # left unchanged, or assigned any accepted ternary reading.
    before_slot = base[b, u-1].copy()
    for s, peer in sorted(graph[b].items()):
        if s < slot:
            for o, x in base[peer, u-1].items():
                before_slot.setdefault(o, x)
    if max(graph[b]) != slot or before_slot != base[RECEIVER]:
        raise ValueError("The two earlier slots leave a different receiver prefix")
    outcomes = set()
    for offer in product((None, 0, 1, 2), repeat=len(base[SENDER])):
        receiver = before_slot.copy()
        for origin, value in zip(base[SENDER], offer, strict=True):
            if value is not None:
                receiver.setdefault(origin, value)
        outcomes.add(tuple(sorted(receiver.items())))
    # A legitimate native change to the sender's opening load has reached this
    # receiver before the disputed read. Its arrival is a different event.
    opening = []
    for value in (0, 1, 2):
        prepared, first = replay(graph, {**loads, a: value}, depth)
        check_native(graph, {**loads, a: value}, depth, prepared, first)
        arrived = next(step for step in range(u+1) if a in prepared[b, step])
        opening.append([value, arrived, first[b, arrived][a], prepared[RECEIVER][a]])
    tagged_readings = []
    for value in (0, 1, 2):
        tagged, tagged_slots = replay(graph, loads, depth, write=(SENDER, {marker: value}))
        tagged_readings.append([value, tagged_slots[RECEIVER][marker], tagged[RECEIVER][marker]])
    delayed, _ = replay(graph, loads, depth, write=((a, t+1), {marker: code}))
    if marker in base[RECEIVER] or marker in delayed[RECEIVER] or marker in before_slot:
        raise ValueError("A withheld or delayed reference arrives at the registered event")
    return {"source": list(SENDER), "receiver": list(RECEIVER), "slot": slot,
            "source_words": sorted(base[SENDER].items()),
            "receiver_previous_words": sorted(base[b, u-1].items()),
            "native_new_origins_and_slots": sorted(ingress[RECEIVER].items()),
            "existing_address_offers": 4**len(base[SENDER]), "distinct_receiver_catalogues": len(outcomes),
            "opening_load_version_slot_and_receiver_reading": opening,
            "whole_consultation_omitted_same_complete_window": muted == base and muted_slots == ingress,
            "fresh_load_first_slot_and_receiver_reading": tagged_readings,
            "one_version_late_detected_at_registered_event": marker in delayed[RECEIVER]}


def report():
    graph, loads, depth = window()
    base, ingress = replay(graph, loads, depth)
    distances = check_native(graph, loads, depth, base, ingress)
    central = {o: (v, s, loads[o]) for v in range(STOP+1)
               for o, s in ingress[chart.CENTRE, v].items()}
    if central != chart.first_receipts():
        raise ValueError("The replay misses an archived central first receipt")
    _, ancestry = productive_ancestors(graph, ingress)
    events = sorted((e for e in ancestry[chart.CENTRE, STOP] if (chart.CENTRE, 0) in ancestry[e]),
                    key=lambda e: (e[1], e[0]))
    if set(events) != {e for e in base if depth[e[0]] <= e[1]}:
        raise ValueError("The productive and consultation windows have different events")
    routes = {e: supplier_paths(graph, base, ingress, e) for e in events}
    # This is an actual remote origin in the selected run. The controller supplies
    # its record to one chosen snapshot. It cannot reach this window unaided.
    run = json.loads((HERE.parents[2]/"runs/level202-r3000/level202-central.json").read_bytes())
    marker = run["deepest_origin_key_offset"]
    if marker in loads or run["last_exact_version"] <= STOP:
        raise ValueError("The outside reference has appeared inside the measured prefix")
    code = run["deepest_origin_load"]
    rank_counts = Counter()
    records, fresh_only, splices = [], [], []
    for i, source in enumerate(events):
        changes = {origin: (value+1) % 3 for origin, value in base[source].items()}
        changed, _ = replay(graph, loads, depth, write=(source, changes))
        tagged, _ = replay(graph, loads, depth, write=(source, {marker: code}))
        ranks, tagged_mask, productive_mask = [], 0, 0
        for j in range(i+1, len(events)):
            receiver = events[j]
            actual = {o for o, v in base[receiver].items() if v != changed[receiver][o]}
            forecast = {o for o, path in routes[receiver].items() if source in path}
            reached = marker in tagged[receiver]
            predicted = distances[source[0]][receiver[0]] <= receiver[1]-source[1]
            if actual != forecast or reached != predicted or (reached and tagged[receiver][marker] != code):
                raise ValueError("A held address or value disagrees with the separate route prediction")
            productive = source in ancestry[receiver]
            if (actual and not productive) or (productive and not reached):
                raise ValueError("A recorded lineage escapes its productive or consultation cone")
            ranks.append(len(actual))
            rank_counts[len(actual)] += 1
            productive_mask |= int(productive) << j
            tagged_mask |= int(reached) << j
            if reached and not productive:
                fresh_only.append([i, j])
            if productive and not actual:
                splices.append([i, j])
        records.append({"carried_origin_counts_at_later_indices_u8_hex": bytes(ranks).hex(),
                        "productive_receiver_bits_hex": hex(productive_mask),
                        "fresh_receiver_bits_hex": hex(tagged_mask)})
    witness = None
    for i, j in splices:
        for k in range(i+1, j):
            left = sorted(o for o, path in routes[events[k]].items() if events[i] in path)
            right = sorted(o for o, path in routes[events[j]].items() if events[k] in path)
            if left and right:
                witness = {"source_middle_receiver_indices": [i, k, j],
                           "source_to_middle_origins": left, "middle_to_receiver_origins": right}
                break
        if witness is not None:
            break
    if witness is None:
        raise ValueError("No direct origin-lineage transitivity control")
    return {"release": chart.RELEASE, "centre": chart.CENTRE, "version": STOP,
            "central_archived_receipts": len(central), "replayed_snapshots": len(base),
            "source_reference": {"archive_offset": marker, "load": code, "native_central_arrival": run["last_exact_version"]},
            "events_in_matrix_order": events, "matrix": records,
            "event_pairs_examined": sum(rank_counts.values()), "carried_rank_histogram": sorted(rank_counts.items()),
            "productive_pairs": sum(int(r["productive_receiver_bits_hex"], 16).bit_count() for r in records),
            "fresh_pairs": sum(int(r["fresh_receiver_bits_hex"], 16).bit_count() for r in records),
            "fresh_without_productive_pair_indices": fresh_only, "productive_without_single_lineage_pairs": splices,
            "nontransitive_lineage_witness": witness,
            "disputed_gateway": disputed_gateway(graph, loads, depth, base, ingress, marker, code)}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        if not matches(OUT, result):
            raise SystemExit("Different address-resolved journal transfer")
        print("Verified the held journal responses and the disputed gateway.")
    else:
        print(json.dumps(result, indent=2))
