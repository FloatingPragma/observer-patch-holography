"""Compile the primary sharp-receipt event order in both 320-observer replays.

From RER run python -B -m model.candidate_laws.reciprocal_seam.experiments.causal_order.replay
with --output-dir DIR and optionally --table PATH. Authenticated read-from
and enrolled endpoint succession are separate relations on the same records.


Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import networkx as nx

from ..neutral_current.native_preparation import NativePreparation, TABLE_HASH, build_table


def home(owner):
    return f"home/{owner}"


def consent(owner, slot):
    return f"consent/{owner}/{slot}"


def prep(owner):
    return f"p/{owner}"


def seam(a, b):
    return f"s/{a}/{b}"


def decode(rows, runner):
    gates = {}
    for a, peers in enumerate(runner.graph):
        for s, neighbour in enumerate(peers):
            b = int(neighbour)
            if a >= b:
                continue
            t = int(runner.reverse[a, s])
            if runner.graph[b, t] != a or runner.reverse[b, t] != s:
                raise ValueError("Nonreciprocal port assignment")
            x, y = int(rows[a, 4 + s]), int(rows[b, 4 + t])
            depths = [
                int.from_bytes(r[8 + 2 * i : 10 + 2 * i].tobytes(), "little")
                for r, i in [(rows[a], s), (rows[b], t)]
            ]
            loads = [x & 3, (x >> 2) & 3]
            if [y & 3, (y >> 2) & 3] != loads[::-1] or x >> 4 != y >> 4 or depths[0] != depths[1]:
                raise ValueError("Incompatible reciprocal records")
            enrolled = [int(rows[u, 7]) >> i & 1 for u, i in ((a, s), (b, t))]
            decision = x >> 4
            if (decision == 3) != (not all(enrolled)) or (decision == 3) != (depths[0] == 0):
                raise ValueError("Enrollment or Book depth disagrees with receipt")
            if all(enrolled) and decision != int(set(loads) == {0, 2}):
                raise ValueError("Invalid coarse material reading")
            gates[seam(a, b)] = dict(
                owners=[a, b],
                slots=[s, t],
                ports=[int(runner.ports[a, s]), int(runner.ports[b, t])],
                enrollment=enrolled,
                decision=decision,
                loads=loads if all(enrolled) else None,
                book_depth=depths[0],
            )
    if len(gates) != 3 * len(rows) // 2:
        raise ValueError("Incomplete primary receipt set")
    return gates


def thread(rows, gates, order):
    records, versions = {}, {}

    def append(event, reads, writes):
        if event in records:
            raise ValueError("Duplicate event address")
        cited = {}
        for register, expected in reads.items():
            parent, value = versions[register]
            if value != expected or records[parent]["writes"][register] != expected:
                raise ValueError("Witness fails exact last-writer/value authentication")
            cited[register] = [parent, value]
        records[event] = dict(reads=cited, writes=writes)
        for register, value in writes.items():
            versions[register] = (event, value)

    for a, row in enumerate(rows):
        writes = {home(a): int(row[0])}
        for slot in range(3):
            writes[consent(a, slot)] = int(row[7]) >> slot & 1
        append(prep(a), {}, writes)
    for event in order:
        data = gates[event]
        reads = {
            consent(a, s): enrolled
            for a, s, enrolled in zip(data["owners"], data["slots"], data["enrollment"], strict=True)
        }
        label = dict(
            enrollment=data["enrollment"], decision=data["decision"], compared_loads=data["loads"]
        )
        writes = {f"receipt/{event}": label}
        if data["loads"] is not None:
            for a, load in zip(data["owners"], data["loads"], strict=True):
                reads[home(a)] = load
                if data["decision"] == 1:
                    writes[home(a)] = 1
        append(event, reads, writes)
    if [versions[home(i)][1] for i in range(len(rows))] != rows[:, 1].tolist():
        raise ValueError("Threaded material replay differs from settled observer records")
    return records, versions


def book_order(runner, gates, by_ballot):
    # The native Book checks a larger conflict footprint than the material
    # endpoints. Reproduce its public depth without using it as a parent edge.
    last_depth = [0] * len(runner.graph)
    for event in by_ballot:
        record = gates[event]
        if record["decision"] == 3:
            continue
        a, b = record["owners"]
        footprint = {a, b, *map(int, runner.graph[a]), *map(int, runner.graph[b])}
        depth = 1 + max(last_depth[i] for i in footprint)
        if record["book_depth"] != depth:
            raise ValueError("Native resource conflict depth differs")
        for i in footprint:
            last_depth[i] = depth


def recover_writers_from_receipts(rows, gates, records, versions):
    # The only material transition at a home is 0/2 -> 1. A home with load
    # one cannot take part in another strict formation. Distinct before and
    # after values therefore determine the material writer without sorting.
    strict_at = {}
    for event, gate in gates.items():
        if gate["decision"] == 1:
            for owner in gate["owners"]:
                if owner in strict_at:
                    raise ValueError("Several receipts claim a strict write to the same home")
                strict_at[owner] = event
    counts = Counter()
    for event, gate in gates.items():
        reads = records[event]["reads"]
        for index, (owner, slot) in enumerate(zip(gate["owners"], gate["slots"], strict=True)):
            if reads[consent(owner, slot)] != [prep(owner), gate["enrollment"][index]]:
                raise ValueError("The sealed endpoint does not authenticate enrollment")
            counts["enrollment_from_own_seal"] += 1
            if gate["loads"] is None:
                continue
            value = gate["loads"][index]
            initial = int(rows[owner, 0])
            if value == initial:
                expected = prep(owner)
                counts["material_from_own_seal"] += 1
            elif initial in (0, 2) and value == 1 and owner in strict_at:
                expected = strict_at[owner]
                counts["material_from_unique_strict_receipt"] += 1
            else:
                raise ValueError("Public load history does not identify its writer")
            if reads[home(owner)] != [expected, value]:
                raise ValueError("Order-free writer reconstruction disagrees with thread")
    for owner in range(len(rows)):
        if versions[home(owner)][0] != strict_at.get(owner, prep(owner)):
            raise ValueError("Settled home writer differs between reconstructions")
    counts["settled_home_writers"] = len(rows)
    return dict(counts)


def endpoint_succession(gates, owners):
    graph = nx.DiGraph()
    graph.add_nodes_from(gates)
    local = [[] for _ in range(owners)]
    for event, record in gates.items():
        for a in record["owners"]:
            if record["decision"] == 3:
                # An abstention has no ordered material step; only enrollment
                # and the two preparations precede its published decision.
                graph.add_edge(prep(a), event)
            else:
                local[a].append((record["book_depth"], event))
    for a, history in enumerate(local):
        graph.add_node(prep(a))
        history.sort()
        if len(set(d for d, _ in history)) != len(history):
            raise ValueError("Indistinguishable ordered enrolled steps at one owner")
        previous = prep(a)
        for _, event in history:
            graph.add_edge(previous, event)
            previous = event
    return graph


def summarize(graph):
    if not nx.is_directed_acyclic_graph(graph):
        raise ValueError("Cycle in purported event order")
    closure = nx.transitive_closure_dag(graph)
    covers = nx.transitive_reduction(graph)
    if set(nx.transitive_closure_dag(covers).edges) != set(closure.edges):
        raise ValueError("Exported covers do not recover the order")
    heights = {}
    for event in nx.topological_sort(graph):
        heights[event] = max((heights[x] + 1 for x in graph.predecessors(event)), default=0)
    question = seam(10, 13)
    paths = {
        p: nx.shortest_path(graph, p, question) if (p, question) in closure.edges else None
        for p in [prep(8), prep(20), seam(8, 20)]
    }
    summary = dict(
        events=len(graph),
        direct_edges=graph.number_of_edges(),
        covers=covers.number_of_edges(),
        strict_ordered_pairs=closure.number_of_edges(),
        roots=sum(x == 0 for x in heights.values()),
        maximum_height_in_edges=max(heights.values()),
        target_height=heights[question],
        source_to_target_paths=paths,
    )
    return sorted(map(list, covers.edges)), summary


def compile_arm(rows, runner, later, copies):
    gates = decode(rows, runner)
    ballots = [int.from_bytes(row[14:22].tobytes(), "little") for row in rows]
    if len(set(ballots)) != len(ballots):
        raise ValueError("Unsealed priority ambiguity")
    by_ballot = sorted(
        gates, key=lambda e: sorted([ballots[i] for i in gates[e]["owners"]], reverse=True), reverse=True
    )
    book_order(runner, gates, by_ballot)
    records, versions = thread(rows, gates, by_ballot)
    writer_audit = recover_writers_from_receipts(rows, gates, records, versions)
    # Sort by agreed enrolled depth, change unconstrained order and place all
    # abstentions first. The enriched enrolled and abstained menus survive.
    replay_order = sorted(gates, key=lambda e: (gates[e]["book_depth"], e))
    alternative, _ = thread(rows, gates, replay_order)
    if alternative != records:
        raise ValueError("Read-from changed under independent service reorder")

    graph = nx.DiGraph()
    graph.add_nodes_from(records)
    for child, record in records.items():
        graph.add_edges_from((writer, child) for writer, _ in record["reads"].values())
    covers, audit = summarize(graph)
    sequence_covers, sequence_audit = summarize(endpoint_succession(gates, len(rows)))
    parent, load = versions[home(13)]
    delay = next(
        row
        for row in later["locally_clocked_copies"]
        if row["hand_only_round_trips"] == 1 and not row["hand_parked"]
    )
    clicks = delay["material_counts"]["known_double_against_original_13_ready"]
    if int(records[parent]["writes"][home(13)]) != load or clicks != copies * int(load == 0):
        raise ValueError("Later local comparison disagrees with its authenticated resident")
    followup = dict(
        event="later/13/vacancy",
        primary_parent=parent,
        read_register=home(13),
        read_value=load,
        known_double_reference_ready=float(load == 0),
        plus_count_on_matched_copies=clicks,
        copies=copies,
        exposure_in_pi_over_six=delay["exposure_in_pi_over_six"],
        locally_read_hand_phase=delay["measured_hand_phase_radians_principal"],
        prep_8_or_20_is_material_ancestor=any(
            p == parent or nx.has_path(graph, p, parent) for p in (prep(8), prep(20))
        ),
    )
    for name, data in gates.items():
        records[name]["endpoint_slots"] = data["slots"]
        records[name]["native_ports"] = data["ports"]
        records[name]["book_depth"] = data["book_depth"]
    return (
        dict(
            events=records, material_enrollment_covers=covers, endpoint_succession_covers=sequence_covers
        ),
        dict(
            row_sha256=sha256(rows.tobytes()).hexdigest(),
            decisions=dict(Counter(g["decision"] for g in gates.values())),
            maximum_book_depth=max(x["book_depth"] for x in gates.values()),
            alternate_service_order_reproduced_identical_certificates=by_ballot != replay_order,
            order_free_writer_reconstruction=writer_audit,
            read_from=audit,
            endpoint_succession=sequence_audit,
            later=followup,
        ),
    )


def run(runner):
    late_path = Path(__file__).resolve().parents[1] / "../../reciprocal_seam_history/experiments/neutral_current/later_comparison_results.json"
    late = json.loads(late_path.read_text())
    if (
        late["untreated_sha256"] != runner.untreated_hash
        or late["kernel_sha256"] != runner.kernel_hash
        or late["ballot_seed"] != runner.seed
        or late["source"] != [8, 20]
        or late["target"] != [13, 10]
    ):
        raise ValueError("Later measurement belongs to a different history or location")
    graphs, arms = {}, {}
    for loads in ((2, 0), (0, 2)):
        label = f"source_{loads[0]}_{loads[1]}"
        rows = runner.run({8: (loads[0], -1, -1, -1), 20: (loads[1], -1, -1, -1)})
        graphs[label], arms[label] = compile_arm(
            rows, runner, late["arms"][label], late["copies_per_read_setting"]
        )
    return graphs, dict(
        release="20261201-coupled-v2",
        owners=len(runner.graph),
        seed=runner.seed,
        pilot_sha256=runner.untreated_hash,
        acquisition_table_sha256=TABLE_HASH,
        kernel_sha256=runner.kernel_hash,
        later_measurement_sha256=sha256(late_path.read_bytes()).hexdigest(),
        scope="Primary cuts 0 and 1. Per arm p/i identifies i's one sealed preparation and s/a/b identifies the single reciprocal primary decision for a<b. Addresses align the two preparations for comparison. Each arm has its own event payloads and writer versions. The exclusive terminal instruments have separately prepared cohorts.",
        labels="Each preparation writes the sharp home load and three endpoint enrollment bits. Each seam row certifies the two recorded enrollment decisions and, on mutual enrollment, both sharp input loads reconstructed and verified from reciprocal receipts. The outcome is quiet=0, strict=1 or abstained=3. The sharp load pair is unavailable as a material measurement on abstention. This explicit enriched comparison menu has greater support than the coarse one-bit decision alone.",
        ancestry="Reads map each register to its last committed writer and exact pre-read value. Writes give the committed post-values. The wire format supplies the endpoint values and Book depths. Replay reconstructs and checks the writer identifiers. Only a strict write replaces two home loads. Enrolled services at a common endpoint have increasing Book depths. The Hasse covers of their generated order are exported separately. Ballot serialization and conflict depth provide no clock.",
        later_scope="Each arm extends the log with one specified reading using a fresh double reference, fixed consent and a separate clock resource on seam 13–10. The later meter certifies home/13 alone as its primary material input. Its 16,384 simulated copies agree on this deterministic vacancy effect. The primary statistics cover the original bookings. The population clock phase dates the read relative to the start of this instrument.",
        graph_file="primary_orders.json.gz",
        arms=arms,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--table", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory(prefix="rs-order-") as temporary:
        scratch = Path(temporary)
        graphs, audit = run(NativePreparation(scratch, args.table or build_table(scratch), release="20261201-coupled-v2"))
    args.output_dir.mkdir(parents=True, exist_ok=True)
    payload = json.dumps(graphs, sort_keys=True, separators=(",", ":")).encode()
    audit["uncompressed_graph_sha256"] = sha256(payload).hexdigest()
    (args.output_dir / audit["graph_file"]).write_bytes(gzip.compress(payload, mtime=0))
    (args.output_dir / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")


if __name__ == "__main__":
    main()
