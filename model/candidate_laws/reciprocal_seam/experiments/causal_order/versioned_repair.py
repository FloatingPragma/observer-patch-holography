"""Run an asynchronous versioned repair of classical observations on the v2 pilot."""
import argparse
from collections import deque
from dataclasses import dataclass
from hashlib import sha256
import gzip
import json
from pathlib import Path
from random import Random


HERE = Path(__file__).resolve().parent
ARM = "source_2_0"


def pilot():
    raw = gzip.decompress((HERE / "primary_orders.json.gz").read_bytes())
    audit = json.loads((HERE / "audit.json").read_text())
    assert sha256(raw).hexdigest() == audit["uncompressed_graph_sha256"]
    events = json.loads(raw)[ARM]["events"]
    cells = audit["owners"]
    ports = [[] for _ in range(cells)]
    first = [[] for _ in range(cells)]
    loads = [events[f"p/{i}"]["writes"][f"home/{i}"] for i in range(cells)]
    for event, data in events.items():
        if not event.startswith("s/"):
            continue
        receipt = data["writes"][f"receipt/{event}"]
        if receipt["enrollment"] != [1, 1]:
            continue
        a, b = map(int, event.split("/")[1:])
        for j, (owner, peer) in enumerate(((a, b), (b, a))):
            ports[owner].append((data["endpoint_slots"][j], peer))
            first[owner].append((data["book_depth"], receipt["compared_loads"][j]))
    for i, observations in enumerate(first):
        if observations:
            assert min(observations)[1] == loads[i]
    return [sorted(row) for row in ports], loads, audit


def indices(bits):
    while bits:
        bit = bits & -bits
        yield bit.bit_length() - 1
        bits ^= bit


@dataclass(frozen=True)
class Version:
    known: int
    added: int
    one: int
    two: int
    # Each tuple names an actual supplier port, owner, version and selected origins.
    deliveries: tuple


def read(version, origin):
    tag = 1 << origin
    if not version.known & tag:
        raise ValueError("Observer has not received this reading")
    return int(bool(version.one & tag)) + 2 * int(bool(version.two & tag))


def run(ports, loads, order, use_latest=False, *, reference_digest=True):
    n = len(ports)
    histories = [[Version(1 << i, 1 << i, (1 << i) if v == 1 else 0,
                          (1 << i) if v == 2 else 0, ())] for i, v in enumerate(loads)]
    sealed = set()
    ready = set(range(n))
    dispatched = sha256()
    rng = Random(order)
    while ready:
        if order == "ascending":
            owner = min(ready)
        elif order == "descending":
            owner = max(ready)
        else:
            owner = rng.choice(sorted(ready))
        ready.remove(owner)
        step = len(histories[owner])
        previous = histories[owner][-1]
        prior = previous.known
        known = prior
        one, two = previous.one, previous.two
        deliveries = []
        for slot, peer in ports[owner]:
            latest = len(histories[peer]) - 1
            version = latest if use_latest else min(step - 1, latest)
            assert use_latest or version == step - 1 or peer in sealed
            incoming = histories[peer][version]
            added = incoming.known & ~known
            if added:
                deliveries.append((slot, peer, version, added))
                known |= added
                one |= incoming.one & added
                two |= incoming.two & added
        if known == prior:
            if use_latest:
                continue
            sealed.add(owner)
        else:
            histories[owner].append(Version(known, known ^ prior, one, two, tuple(deliveries)))
        dispatched.update(f"{owner}/{step};".encode())
        for candidate in [owner, *(peer for _, peer in ports[owner])]:
            if use_latest:
                if any(histories[j][-1].known & ~histories[candidate][-1].known for _, j in ports[candidate]):
                    ready.add(candidate)
                continue
            if candidate in sealed:
                continue
            required = len(histories[candidate]) - 1
            if all(len(histories[peer]) > required or peer in sealed for _, peer in ports[candidate]):
                ready.add(candidate)
    if not use_latest and len(sealed) != n:
        raise ValueError("Incomplete closure")
    # Large production encodings can hash the same journals directly from
    # their binary fields without converting whole bit masks into decimals.
    if not reference_digest:
        return histories, None, dispatched.hexdigest()
    digest = sha256(json.dumps(loads).encode())
    for owner, records in enumerate(histories):
        for step, record in enumerate(records):
            digest.update(json.dumps([owner, step, record.known, record.added, record.one,
                                      record.two, record.deliveries]).encode())
        digest.update(f"seal/{owner}/{len(records)};".encode())
    return histories, digest.hexdigest(), dispatched.hexdigest()


def distances(ports, start):
    distance = {start: 0}
    todo = deque([start])
    while todo:
        i = todo.popleft()
        for _, j in ports[i]:
            if j not in distance:
                distance[j] = distance[i] + 1
                todo.append(j)
    return distance


def verify(ports, histories, loads):
    # Independently reconstruct exact distances and verify every delivered tag
    # against both the supplying snapshot and the deterministic port choice.
    for i, history in enumerate(histories):
        d = distances(ports, i)
        assert len(history) == max(d.values()) + 1
        for s, v in enumerate(history):
            assert set(indices(v.added)) == {j for j in d if d[j] == s}
            assert set(indices(v.known)) == {j for j in d if d[j] <= s}
            assert all(read(v, j) == loads[j] for j in indices(v.known))
            if not s:
                continue
            for slot, sender, version, origins in v.deliveries:
                assert (slot, sender) in ports[i] and version == s - 1
                assert origins & histories[sender][version].known == origins
                for earlier, neighbor in ports[i]:
                    if earlier < slot:
                        seen = histories[neighbor][min(s-1, len(histories[neighbor])-1)].known
                        assert not (seen & origins)
            assert sum(data[3] for data in v.deliveries) == v.added


def route(histories, receiver, step, origin):
    path = [receiver]
    while receiver != origin:
        matches = [(peer, r) for _, peer, r, mask in histories[receiver][step].deliveries
                   if mask & (1 << origin)]
        assert len(matches) == 1
        receiver, step = matches[0]
        path.append(receiver)
    return list(reversed(path))


def find_fork(ports, histories):
    for receiver, records in enumerate(histories):
        for r, observation in enumerate(records):
            if r < 3 or len(observation.deliveries) < 2:
                continue
            candidates = []
            for _, arm, _, delivered in observation.deliveries:
                exclusive = delivered
                for _, other in ports[receiver]:
                    if other != arm:
                        exclusive &= ~histories[other][min(r - 1, len(histories[other])-1)].known
                if exclusive:
                    candidates.append((arm, next(indices(exclusive))))
            for k, (left, u) in enumerate(candidates):
                for right, v in candidates[k+1:]:
                    common = histories[left][r-1].added & histories[right][r-1].added & observation.added
                    for root in indices(common):
                        a, b = route(histories, left, r-1, root), route(histories, right, r-1, root)
                        if set(a) & set(b) != {root}:
                            continue
                        arm_reads = [read(histories[arm][r-1], root) for arm in (left, right)]
                        pair = [read(observation, j) for j in (u, v)]
                        return {"common_origin": root, "root_load_seen_on_both_arms": arm_reads,
                                "independent_routes_to_arms": [a, b], "arm_version": r-1,
                                "join_observer": receiver, "join_version": r,
                                "exclusive_contributing_origins": [u, v],
                                "join_load_reading": pair, "join_load_sum": sum(pair)}
    raise ValueError("No disjoint two-arm witness with independently necessary evidence")


def interventions(ports, loads, witness, controls):
    native = json.loads(controls.read_text())
    assert sha256(bytes(loads)).hexdigest() == native["baseline_payloads_sha256"]
    root = witness["common_origin"]
    distinct = witness["exclusive_contributing_origins"]
    assert native["source_owner_order"] == [root, *distinct]
    arms = [path[-1] for path in witness["independent_routes_to_arms"]]
    observed = []
    for experiment in native["interventions"]:
        source = experiment["origin"]
        values = loads.copy()
        values[source] = experiment["altered_first_record"]["value"]
        assert sha256(bytes(values)).hexdigest() == experiment["payloads_sha256"]
        histories, _, _ = run(ports, values, "descending")
        version = witness["arm_version"]
        arm_reads = [read(histories[i][version], root) for i in arms]
        receiver = histories[witness["join_observer"]][witness["join_version"]]
        pair = [read(receiver, j) for j in distinct]
        assert (arm_reads != witness["root_load_seen_on_both_arms"]) == (source == root)
        assert arm_reads == [values[root]]*2
        assert (sum(pair) != witness["join_load_sum"]) == (source != root)
        assert read(receiver, root) == values[root]
        observed.append({"changed_origin": source, "both_arm_root_readings": arm_reads,
                         "merged_root_reading": read(receiver, root),
                         "joined_exclusive_readings": pair, "joined_sum": sum(pair)})
    return observed


def experiment(controls=None):
    ports, loads, audit = pilot()
    policies = ["ascending", "descending", *range(6)]
    canonical, dispatches = set(), set()
    reference = None
    for policy in policies:
        histories, digest, dispatch = run(ports, loads, policy)
        if reference is None:
            reference = histories
        elif histories != reference:
            raise ValueError("A different dispatch changed an observer's journal")
        canonical.add(digest)
        dispatches.add(dispatch)
    assert len(canonical) == 1 and len(dispatches) == len(policies)
    verify(ports, histories, loads)
    updates = sorted(len(records)-1 for records in histories)
    witness = find_fork(ports, histories)
    latest_runs = []
    for policy in ("ascending", "descending"):
        latest, latest_hash, _ = run(ports, loads, policy, use_latest=True)
        for a, b in zip(latest, histories, strict=True):
            fp, rp = a[-1], b[-1]
            assert (fp.known, fp.one, fp.two) == (rp.known, rp.one, rp.two)
        latest_runs.append({"policy": policy, "journal_sha256": latest_hash,
                            "productive_updates": sum(len(h)-1 for h in latest),
                            "origins_in_owner_zero_first_comparison": list(indices(latest[0][1].known))})
    assert latest_runs[0]["journal_sha256"] != latest_runs[1]["journal_sha256"]
    remaining = set(range(len(ports)))
    sizes = []
    while remaining:
        component = distances(ports, min(remaining))
        sizes.append(len(component))
        remaining.difference_update(component)
    result = {"variant": "Versioned classical receipt repair on Reciprocal Seam v2",
            "primary_arm": ARM, "primary_rows_sha256": audit["arms"][ARM]["row_sha256"],
            "owners": len(loads), "enrolled_seams": sum(map(len, ports))//2,
            "component_sizes": sorted(sizes), "journals_compared_entry_for_entry": True,
            "policies": policies, "distinct_dispatches": len(dispatches),
            "distinct_completed_journals": len(canonical), "journal_sha256": canonical.pop(),
            "material_preserving_record_updates": sum(updates), "terminal_seals": len(loads),
            "local_updates_min_median_max": [updates[0], updates[len(updates)//2], updates[-1]],
            "fork_and_join": witness, "same_input_latest_version_controls": latest_runs}
    if controls:
        result["native_preparation_controls"] = interventions(ports, loads, witness, controls)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(experiment(args.controls), indent=2) + "\n")
