"""Compare completed observer records after reversing one admitted source phase.

From RER, run python3 -B model/candidate_laws/reciprocal_seam_history/experiments/phase_arrival/replay.py
with --output PATH to save the JSON. The program regenerates the 320-owner pilot
wiring and response table, compiles the deposited kernel with two settable inputs
and checks its untreated records against the registered pilot hash.
"""

from argparse import ArgumentParser
from collections import Counter, deque
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np


def graph_distances(neighbors, source):
    distance = [-1] * len(neighbors)
    distance[source] = 0
    queue = deque([source])
    while queue:
        owner = queue.popleft()
        for neighbor in neighbors[owner]:
            neighbor = int(neighbor)
            if distance[neighbor] == -1:
                distance[neighbor] = distance[owner] + 1
                queue.append(neighbor)
    if min(distance) < 0:
        raise ValueError("Pilot has disconnected cells")
    return distance


def instrumented_source(original):
    """Override only the preparation controls for one native address."""
    include = '#include "boundary_closure.hpp"'
    owners = 'Key n=std::stoull(args.at("--owners"));'
    collar = 'unsigned sign=choice(seed,k,58,2),copy=choice(seed,k,59,2);'
    stock = 'unsigned trial=choice(seed,k,32,157),blade=choice(seed,k,33,24);'
    changes = {
        include: include + """
static long selected_source = -1;
static int collar_sign = -1;
static int stock_trial = -1;
""",
        owners: """if (args.count("--source")) selected_source = std::stol(args.at("--source"));
    if (args.count("--collar-sign")) collar_sign = std::stoi(args.at("--collar-sign"));
    if (args.count("--stock-trial")) stock_trial = std::stoi(args.at("--stock-trial"));
    """ + owners,
        collar: collar + """
        if (a == selected_source && collar_sign >= 0) sign = collar_sign;""",
        stock: stock + """
        if (a == selected_source && stock_trial >= 0) {
            trial = stock_trial;
            blade = 2;
        }""",
    }
    for old, new in changes.items():
        if original.count(old) != 1:
            raise ValueError("The registered producer input site has changed")
        original = original.replace(old, new)
    return original


def experiment(rer, folder):
    sys.path.insert(0, str(rer))
    from model.candidate_laws.reciprocal_seam_history.replay import GEOMETRY_FILES, HERE as V1_REPLAY, topology

    producer = rer / "model/candidate_laws/reciprocal_seam/coupled"
    pilot = json.loads((producer / "pilot-audit.json").read_text())
    wiring = json.loads((V1_REPLAY / "pilot.json").read_text())
    neighbors, reciprocal, ports, colors = topology(2, wiring["native_root"])
    owners = len(neighbors)
    if owners != pilot["owners"]:
        raise ValueError("Incorrect pilot size")
    for name, values in zip(GEOMETRY_FILES, (neighbors, reciprocal, ports, colors), strict=True):
        values.tofile(folder / name)

    subprocess.run([
        sys.executable, "-B", producer / "make_tables.py", "--rer", rer,
        "--repair", producer, "--out", folder,
    ], check=True, stdout=sys.stderr)
    contract = json.loads((folder / "table-contract.json").read_text())
    table = folder / "tables.bin"
    table_hash = sha256(table.read_bytes()).hexdigest()
    if table_hash != contract["tables_sha256"]:
        raise ValueError("Response table differs from its contract")
    if contract["trials"][1:3] != [[[0, 1]], [[0, -1]]] or contract["analyzers"][2] != "22-33":
        raise ValueError("Unexpected registered signed port or detector")

    kernel = producer / "coupled_run.cpp"
    code = folder / "intervention.cpp"
    code.write_text(instrumented_source(kernel.read_text()))
    executable = folder / "run"
    subprocess.run([
        "c++", "-std=c++17", "-O2", "-I", str(producer), code, "-o", executable,
    ], check=True)

    def run(*settings):
        # The native producer refuses to overwrite a prior history.
        rows = folder / ("rows" + "-".join(settings) + ".u8")
        subprocess.run([
            executable, "--geometry", folder, "--owners", str(owners),
            "--seed", str(pilot["seed"]), "--keys", "implicit", "--core", "all",
            "--tables", table, "--rows", rows, "--summary", folder / "summary.json",
            *settings,
        ], check=True)
        return np.fromfile(rows, dtype="u1").reshape(owners, 48)

    baseline = run()
    baseline_hash = sha256(baseline.tobytes()).hexdigest()
    if baseline_hash != pilot["full_row_digest"]:
        raise ValueError("Untreated records differ from the independent native pilot")

    sources = np.flatnonzero(baseline[:, 22] == 1)
    compared_rows = Counter()
    changed_rows = Counter()
    copy_count = Counter()
    reunion_count = Counter()
    stock_count = 0
    stock_copy_changes = 0
    stock_corrected_copy_changes = 0
    collar_examples = []
    stock_examples = []

    for source_id in sources:
        source = int(source_id)
        distance = graph_distances(neighbors, source)
        receiver_slot = int(baseline[source, 23])
        receiver = int(neighbors[source, receiver_slot])
        plus = run("--source", str(source), "--collar-sign", "0")
        minus = run("--source", str(source), "--collar-sign", "1")
        # In the source's collar byte, bit 0 is the preparation, bit 1 the
        # deliberate copy setting, and bit 2 the recorded reunion detector.
        copy = int((plus[source, 44] >> 1) & 1)
        plus_reunion = int((plus[source, 44] >> 2) & 1)
        minus_reunion = int((minus[source, 44] >> 2) & 1)
        diffs = np.flatnonzero(plus.ravel() != minus.ravel()).tolist()
        if diffs != [48 * source + 44] or ((minus[source, 44] >> 1) & 1) != copy:
            raise ValueError("A record outside the registered collar intervention changed")
        if (plus_reunion != minus_reunion) != (copy == 0):
            raise ValueError("Local reunion disagrees with the original instrument")
        copy_count[copy] += 1
        reunion_count[copy] += int(plus_reunion != minus_reunion)
        compared_rows.update(distance)
        changed_rows.update(distance[i] for i in np.flatnonzero(np.any(plus != minus, axis=1)))
        if copy == 0 and len(collar_examples) < 2:
            collar_examples.append({
                "source": source, "booked_neighbor": receiver, "two_hop_observer": distance.index(2),
                "source_reunion_for_positive_phase": plus_reunion,
                "source_reunion_for_negative_phase": minus_reunion,
                "booked_neighbor_all_48_bytes_match": bool(np.array_equal(plus[receiver], minus[receiver])),
            })

        # This is a different intervention on the pre-existing held stock.
        # The peer mirrors source detector bits. Stock probe times differ for
        # the two admitted signed pulses, so the control counts stock bits only.
        if baseline[source, 2] != 1:
            continue
        positive = run("--source", str(source), "--stock-trial", "1")
        negative = run("--source", str(source), "--stock-trial", "2")
        peer_slot = int(reciprocal[source, receiver_slot])
        copies = [int(arm[receiver, 37 + peer_slot]) for arm in (positive, negative)]
        detector_bits = [(int(arm[source, 31]) << 1) | int(arm[source, 32]) for arm in (positive, negative)]
        if [(copy_bits & 3) for copy_bits in copies] != detector_bits:
            raise ValueError("A receiving observer's stock receipt differs from its source")
        affected = np.flatnonzero(np.any(positive != negative, axis=1))
        if set(affected) - {source, receiver}:
            raise ValueError("A stock-pulse setting altered a record outside its booked pair")
        stock_count += 1
        stock_copy_changes += int(copies[0] != copies[1])
        stock_corrected_copy_changes += int((copies[0] & 1) != (copies[1] & 1))
        if copies[0] != copies[1] and len(stock_examples) < 5:
            stock_examples.append({
                "source": source, "booked_neighbor": receiver,
                "positive_and_negative_neighbor_receipt_bytes": copies,
            })

    histogram = [
        {"gateway_distance": d, "source_observer_pairs": compared_rows[d], "different_observer_rows": changed_rows[d]}
        for d in sorted(compared_rows)
    ]
    return {
        "release": "20261201-coupled-v2",
        "pilot": {
            "owners": owners, "seed": pilot["seed"], "source_cpp_sha256": sha256(kernel.read_bytes()).hexdigest(),
            "response_table_sha256": table_hash, "untreated_raw_sha256": baseline_hash,
        },
        "intervention": {
            "paired_sources": len(sources),
            "preparation": "At one acquired owner compare the two admitted local collar phases +i and -i. Keep all other draws, stock and port settings, ballot priorities, enrollments and geometry fixed.",
            "readout": "Compare all 48 bytes for each of the 320 observers. Read the local reunion detector separately from the preparation sign. Use the native three-gateway adjacency to count distance.",
            "uncopied_sources": copy_count[0], "uncopied_reunion_changes": reunion_count[0],
            "deliberately_copied_sources": copy_count[1], "deliberately_copied_reunion_changes": reunion_count[1],
            "remote_owner_records_compared": sum(compared_rows.values()) - compared_rows[0],
            "remote_owner_records_changed": sum(changed_rows.values()) - changed_rows[0],
            "comparisons_by_gateway_distance": histogram,
            "examples": collar_examples,
        },
        "control_on_booked_stock": {
            "preparation": "At the same held stock apply the native registered port-zero positive or negative pulse, trials 1 and 2, with the 22-33 analyzer. Each sign uses its native exposure. All random draws stay fixed.",
            "held_sources": stock_count, "changed_receiver_stock_receipt": stock_copy_changes,
            "changed_receiver_corrected_bit": stock_corrected_copy_changes,
            "changed_other_observer_records": 0, "examples": stock_examples,
            "receiver_read": "The receiving owner retains the source detector's raw and corrected results as an enrolled comparison copy. This tests the one-gateway record path. It supplies no independent detector click or arrival time for freely moving radiation.",
        },
        "finite_source_bound": "The collar-sign variable enters the local reunion probability and source byte 44. The receiver copy reads other stock detector bytes. No later grant, detector or emitted signal consumes byte 44. For fixed draws, every other observer's row is identical, at every distance. The same independence holds in distribution when averaging over the draws.",
        "physical_scope": "The native experiment supplies neither a freely evolving field carrying the collar phase nor clocked arrivals at a second distance. Propagation speed of such a field remains unmeasured. The finite zero response applies only to this registered phase and these observer readouts.",
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rer", type=Path, default=Path(__file__).resolve().parents[5],
                        help="RER checkout containing the registered native kernel")
    parser.add_argument("--output", type=Path, help="Save the JSON report here")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="reciprocal-seam-phase-arrival-") as temp:
        result = experiment(args.rer.resolve(), Path(temp))
    encoded = json.dumps(result, indent=2) + "\n"
    if args.output is None:
        sys.stdout.write(encoded)
    else:
        args.output.write_text(encoded)


if __name__ == "__main__":
    main()
