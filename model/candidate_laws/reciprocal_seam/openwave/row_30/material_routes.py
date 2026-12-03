"""Compare native receipts for two sharp material launches arriving at one station.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""

from model.candidate_laws.reciprocal_seam_history.source import archived_run_path
import argparse
from collections import defaultdict
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

from ...experiments.neutral_current.native_preparation import NativePreparation, build_table
from ...thermal_probes.material.switch import contacts, trace
from model.experiments.joined_seam.replay import LOADS, VACANT, WEAK_DOWN, charged_write


HERE = Path(__file__).resolve().parent


def phase_control():
    """A sharp-load detector after one unmarked, charge-conserving two-site launch."""
    basis = list(product(range(len(LOADS)), repeat=2))
    columns = [charged_write(*key) for key in basis]
    launch = [(WEAK_DOWN, VACANT), (VACANT, WEAK_DOWN)]
    for key in launch:
        column = columns[basis.index(key)]
        if any(abs(label[1]) == 2 for label in column):
            raise ValueError("Launch enters a strict branch")
        recovered = [sum(sp.conjugate(other.get(k, 0)) * v for k, v in column.items())
                     for other in columns]
        if recovered != [int(pair == key) for pair in basis]:
            raise ValueError("Native quiet return changes a path")
    exchange = sp.Matrix([[0, 1], [1, 0]])
    half_exchange = (sp.eye(2) + sp.I * exchange) / sp.sqrt(2)
    if sp.simplify(half_exchange.H * half_exchange) != sp.eye(2):
        raise ValueError("Nonunitary control")
    output = {}
    for label, operation in (("native_quiet", sp.eye(2)), ("changed_quiet", half_exchange)):
        output[label] = []
        for phase in (sp.I, -sp.I):
            result = operation * sp.Matrix([1, phase]) / sp.sqrt(2)
            output[label].append(str(sp.simplify(abs(result[0])**2)))
    if output != {"native_quiet": ["1/2", "1/2"], "changed_quiet": ["0", "1"]}:
        raise ValueError("Two-site phase sensitivity check failed")
    return output


def local_histories(rows):
    """Own load at preparation and after each enrolled contact in local order."""
    history = []
    for row in rows:
        reads = [int(row[0])]
        for slot in np.argsort(row[8:14].copy().view("<u2")):
            word = int(row[4 + slot])
            before, decision = word & 3, word >> 4
            if decision == 3:
                continue
            if before != reads[-1] or decision not in (0, 1):
                raise ValueError("Contact contradicts the preceding local reading")
            reads.append(1 if decision else before)
        if reads[-1] != row[1]:
            raise ValueError("Release differs from the last local reading")
        history.append(np.array(reads, dtype=int))
    return history


def measure(native, spec):
    path = archived_run_path(spec["archive"])
    digest = sha256(path.read_bytes()).hexdigest()
    if digest != spec["archive_sha256"] or native.kernel_hash != spec["native_provenance"]["kernel_sha256"]:
        raise ValueError("Release input or native material kernel changed")
    with np.load(path, allow_pickle=False) as data:
        if not all(np.array_equal(data[key], value) for key, value in (
            ("primary_rows", native.untreated), ("neighbors", native.graph),
            ("reverse", native.reverse), ("mouths", native.ports),
        )):
            raise ValueError("Rebuilt preparation differs from the archived sphere")
    rows, graph = native.untreated, native.graph
    events = contacts(lambda i: (tuple(map(int, graph[i])), rows[i]))
    sham_histories = local_histories(rows)
    owners, slots = np.nonzero((rows[:, 4:7] >> 4 != 3) & (np.arange(len(rows))[:, None] < graph))
    peers = graph[owners, slots]
    back = native.reverse[owners, slots]
    sham_flags = rows[owners, 4 + slots] >> 4
    arms = []
    meetings = {}
    for delta in (-1, 1):
        endpoints = defaultdict(list)
        occupied_intervals = [0, 0]
        transient_example = None
        for source, load in enumerate(rows[:, 0]):
            prepared = int(load) + delta
            if prepared not in (0, 1, 2):
                continue
            trial = native.run({source: (prepared, -1, -1, -1)})
            path_owners, _ = trace(events, source, delta)
            destination = path_owners[-1]
            difference = trial[:, 1].astype(int) - rows[:, 1]
            if np.flatnonzero(difference).tolist() != [destination] or difference[destination] != delta:
                raise ValueError("Native settled sharp readings disagree with the trace")
            flags = trial[owners, 4 + slots] >> 4
            if not (np.array_equal(flags, trial[peers, 4 + back] >> 4)
                    and np.all(flags <= 1) and np.array_equal(trial[:, 7:14], rows[:, 7:14])):
                raise ValueError("Arm changed enrollment, service depths or reciprocal guard agreement")
            changed = frozenset(map(int, np.flatnonzero(flags != sham_flags)))
            for receiver, (arm, sham) in enumerate(zip(local_histories(trial), sham_histories, strict=True)):
                profile = delta * (arm - sham)
                if not np.isin(profile, (0, 1)).all():
                    raise ValueError("A receiver read a different signed amount")
                starts = np.flatnonzero(np.diff(np.r_[0, profile]) == 1)
                if len(starts) > 1:
                    raise ValueError("The signed response disappeared and then returned")
                occupied_intervals[len(starts)] += 1
                if transient_example is None and len(starts) and profile[0] == profile[-1] == 0:
                    transient_example = {"source": source, "receiver": receiver,
                                         "arm": arm.tolist(), "sham": sham.tolist()}
            endpoints[destination].append((source, changed))
            arms.append({"source": source, "sign": delta, "path": path_owners,
                         "changed_guard_edges": sorted(changed)})
        colliding = both_travel = 0
        witness = None
        for destination, group in sorted(endpoints.items()):
            for (left, marked_left), (right, marked_right) in combinations(group, 2):
                colliding += 1
                distinguishing = sorted(marked_left ^ marked_right)
                if not distinguishing:
                    raise ValueError("Two distinct launches coalesced with identical strict/quiet records")
                if destination not in (left, right):
                    both_travel += 1
                    if witness is None:
                        edge = distinguishing[0]
                        witness = {
                            "launches": [left, right], "common_receiver": destination,
                            "witness_edge": [int(owners[edge]), int(peers[edge])],
                            "respective_guard_bits": [
                                int(sham_flags[edge]) ^ int(edge in changed)
                                for changed in (marked_left, marked_right)
                            ],
                        }
        meetings[str(delta)] = {"launches": sum(map(len, endpoints.values())),
                                "pairs_with_common_destination": colliding,
                                "both_launches_displaced": both_travel,
                                "distinguishable_by_guards": colliding,
                                "receiver_histories_with_zero_or_one_occupied_interval": occupied_intervals,
                                "first_complete_local_pulse": transient_example,
                                "first_two_displaced_by_receiver_then_sources": witness}
    return {"level": spec["level"], "seed": spec["seed"], "archive_sha256": digest,
            "enrolled_edge_endpoints": np.column_stack((owners, peers)).tolist(),
            "sham_strict_edge_indices": np.flatnonzero(sham_flags).tolist(),
            "meetings": meetings, "all_launches": arms}


def run(table):
    manifest = json.loads(archived_run_path("manifest.json").read_text())
    surveys = []
    with TemporaryDirectory() as temp:
        work = Path(temp)
        table = table or build_table(work)
        for level in (1, 2):
            spec = next(entry for entry in manifest["runs"] if entry["level"] == level)
            directory = work / f"level{level}"
            directory.mkdir()
            native = NativePreparation(directory, table, level=level, seed=spec["seed"], release="20261201-coupled-v2")
            surveys.append(measure(native, spec))
    return {"release": manifest["release"], "two_site_control_left_load_for_phases_plus_i_minus_i":
            phase_control(), "surveys": surveys}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, help="release detector table (checked against SHA-256)")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.table)
    if args.verify:
        if result != json.loads((HERE / "material-routes.json").read_text()):
            raise ValueError("Acquired route or receipt changed")
        print("Verified the sharp launches and their reciprocal guard records on both spheres.")
    else:
        print(json.dumps(result, indent=2))
