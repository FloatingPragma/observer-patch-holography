"""Replay a one-consent control and evaluate a separately routed weak-meter panel.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""

import argparse
import ctypes
from hashlib import sha256
import json
from math import ceil, comb, log
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from model.candidate_laws.reciprocal_seam_history.source import stage_sources

from ...coupled.native import BOUNDARY_HASH, TABLE_HASH, build_table
from ...experiments.neutral_current.native_preparation import LEGACY_KERNEL_HASH as KERNEL_HASH
from ...engine import native_inputs, observer_journal
from . import free_meter as meter
from .blind_localization import locate


OWNER = 0
LEFT, RIGHT = 101, 266
HERE = Path(__file__).resolve().parent


def digest(data):
    return sha256(data).hexdigest()


def arrivals(journal):
    facts = {journal["owner"]: journal["initial_load"]}
    for version in journal["versions"]:
        for delivery in version["deliveries"]:
            for site, reading in delivery["readings"]:
                if site in facts:
                    raise ValueError("Duplicated origin")
                facts[site] = reading
    return facts


def infer_strict_pairs(graph, received):
    """Only public wiring and one receiver's packed origin/load/version measurements."""
    visible = received != 65535
    versions = received >> 4
    loads = (received >> 2) & 3
    required = set()
    for owner in np.flatnonzero(visible & (versions > 0)):
        candidates = [int(peer) for peer in graph[owner]
                      if visible[peer] and int(versions[peer]) + 1 == versions[owner]]
        meter.check(bool(candidates), "Reachable origin has no possible shortest-path predecessor")
        if len(candidates) == 1:
            required.add(tuple(sorted((int(owner), candidates[0]))))

    pairs = []
    for a, b in sorted(required):
        if {int(loads[a]), int(loads[b])} != {0, 2}:
            continue
        ends = [(a, b), (b, a)]
        if all({int(v) for v in graph[x] if visible[v] and loads[v] == loads[y]} == {y}
               for x, y in ends):
            pairs.append((a, b))
    return pairs


def score_history(spec, runs):
    path = runs / spec["archive"]
    meter.check(digest(path.read_bytes()) == spec["archive_sha256"], "Archive digest mismatch")
    with np.load(path, allow_pickle=False) as a:
        received = a["first_receipts"][OWNER]
        predictions = infer_strict_pairs(a["neighbors"], received)
    # Only now open the paired material records to score identity and the later contacts.
    _, births, _ = meter.release(runs, spec)
    truth = {(int(a), int(b)): [int(i), int(j)] for a, b, i, j in births
             if received[a] != 65535 and received[b] != 65535}
    meter.check(all(p in truth for p in predictions), "Single-history prediction failed blind scoring")
    return {"level": spec["level"], "observer": OWNER, "archive_sha256": spec["archive_sha256"],
            "reachable_origins": int(np.count_nonzero(received != 65535)),
            "certified_pairs": [{"addresses": list(p), "later_contacts_on_unblinding": truth[p]}
                                for p in predictions],
            "total_measured_formations_inside_observer_component": len(truth)}


def replay(scratch, table, seed, graph, reverse, mouths, slot):
    coupled = stage_sources(scratch)
    for name, expected in (("coupled_run.cpp", KERNEL_HASH),
                           ("boundary_closure.hpp", BOUNDARY_HASH)):
        meter.check(digest((coupled / name).read_bytes()) == expected, "Changed native input " + name)
    meter.check(digest(table.read_bytes()) == TABLE_HASH, "Changed acquisition table")
    shared = scratch / "consent.so"
    subprocess.run(["c++", "-std=c++17", "-O2", "-shared", "-fPIC", "-I", coupled,
                    HERE / "observer_consent.cpp", "-o", shared], check=True)
    library = ctypes.CDLL(str(shared))
    acquire = library.replay_consent
    acquire.argtypes = [ctypes.c_char_p, ctypes.c_uint32, ctypes.c_uint64,
                        *([ctypes.c_void_p] * 3), ctypes.c_uint32, ctypes.c_uint, ctypes.c_void_p]
    acquire.restype = ctypes.c_int
    results = []
    for withheld_at in (len(graph), LEFT):
        rows = np.empty((len(graph), 48), dtype="u1")
        status = acquire(bytes(table), len(graph), seed, graph.ctypes.data, reverse.ctypes.data,
                         mouths.ctypes.data, withheld_at, slot, rows.ctypes.data)
        meter.check(status == 0, "Native replay failed")
        results.append(rows)
    return results


def native_test(graph, reverse, original, withheld, packed, births, slot):
    back = reverse[LEFT, slot]
    pair = [int(original[LEFT, 4 + slot]), int(original[RIGHT, 4 + back])]
    refused = [int(withheld[LEFT, 4 + slot]), int(withheld[RIGHT, 4 + back])]
    meter.check(all(value >> 4 == 1 for value in pair) and all(value >> 4 == 3 for value in refused),
                "Consent intervention did not remove this strict write")
    later = births[np.all(births[:, :2] == [LEFT, RIGHT], axis=1), 2:]
    meter.check(later.tolist() == [[2, 2]], "Changed later contact count")
    original_ports, original_loads = native_inputs(graph, reverse, original)
    withheld_ports, withheld_loads = native_inputs(graph, reverse, withheld)
    observable = observer_journal(original_ports, original_loads, OWNER)
    meter.check(observable == observer_journal(withheld_ports, withheld_loads, OWNER)
                and np.array_equal(original[OWNER], withheld[OWNER]), "Named observer separates the arms")
    received = arrivals(observable)
    for site, reading in received.items():
        meter.check((packed[OWNER, site] >> 2) & 3 == reading, "Archive reading mismatch")
    meter.check(len(received) == np.count_nonzero(packed[OWNER] != 65535)
                and LEFT in received and RIGHT in received, "Changed reachable component")
    same = []
    for owner in sorted(received):
        if (np.array_equal(original[owner], withheld[owner])
                and observer_journal(original_ports, original_loads, owner)
                == observer_journal(withheld_ports, withheld_loads, owner)):
            same.append(owner)
    return original_ports, sorted(received), {
        "endpoint_consent_withheld_at": [LEFT, slot], "pair_addresses": [LEFT, RIGHT],
        "strict_reciprocal_receipt_bytes": pair, "withheld_reciprocal_receipt_bytes": refused,
        "original_subsequent_primary_contacts": later[0].tolist(),
        "observer": OWNER, "received_origins": len(received),
        "pair_origin_arrival_versions": (packed[OWNER, [LEFT, RIGHT]] >> 4).tolist(),
        "productive_versions": observable["productive_updates"], "seal_version": observable["seal_version"],
        "own_native_record_common_sha256": digest(original[OWNER].tobytes()),
        "own_native_booked_status_byte": int(original[OWNER, 22]),
        "journal_common_sha256": digest(json.dumps(observable, sort_keys=True,
                                                   separators=(",", ":")).encode()),
        "same_native_record_and_full_journal_in_reachable_component": len(same),
        "of_these_with_own_granted_native_detector": sum(int(original[o, 22] == 1) for o in same),
        "withheld_sphere_rows_sha256": digest(withheld.tobytes()),
    }


def meter_trial(ports, sites, loads, births, receipt):
    candidates = comb(len(sites), 2)
    # Three orthogonal settings; separable false selection on one fixed pair <= (2/3)^(3n).
    # Bonferroni then bounds even an adaptive shortlist drawn from all reachable addresses.
    alpha = .01
    per_axis = ceil(log(candidates / alpha) / (3 * log(1.5)))
    singlet = meter.channels()[0, 2]
    tensor = singlet.reshape((meter.SIZE,) * 4)
    product = np.kron(np.trace(tensor, axis1=1, axis2=3), np.trace(tensor, axis1=0, axis2=2))
    streams = np.random.default_rng(np.random.SeedSequence([meter.SEED, 2]))
    source, control = [], []
    for axis, analyzer in zip("XYZ", meter.effects(), strict=True):
        for state, panels, checksum in ((singlet, source, "all_station_readings_sha256"),
                                       (product, control, "uncorrelated_control_sha256")):
            measured = meter.measure(loads, births, state, analyzer, streams)
            meter.check(digest(measured.tobytes()) == receipt["settings"][axis][checksum],
                        "Fresh readings differ from registered free-meter panels")
            panel = np.empty((len(sites), per_axis), dtype=np.int8)
            for copy in range(per_axis):
                # Additional collection procedure: a fresh catalogue for this setting and copy.
                # Zero, one, two encode the local signs minus, inconclusive and plus respectively.
                journal = observer_journal(ports, (measured[:, copy] + 1).tolist(), OWNER)
                readings = arrivals(journal)
                meter.check(sorted(readings) == sites, "Different observer collection domain")
                panel[:, copy] = [readings[s] - 1 for s in sites]
            panels.append(panel)

    # Inference sees only observer 0's forwarded trial-indexed readings.
    _, localized = locate(source)
    _, control_hits = locate(control)
    hits = {(sites[a], sites[b]) for a, b in localized}
    truth = {(int(a), int(b)) for a, b, _, _ in births if a in sites and b in sites}
    four = {(int(a), int(b)) for a, b, x, y in births if x == y == 2 and (a, b) in truth}
    meter.check(truth == hits and not control_hits and (LEFT, RIGHT) in hits, "Blind confirmation differs")
    return {
        "receiver": OWNER, "reachable_addresses": len(sites), "unordered_address_pairs": candidates,
        "registered_axes": ["X", "Y", "Z"], "copies_per_axis_per_arm": per_axis,
        "one_X_copy_opposite_sign_pairs": len(locate([source[0][:, :1]])[0]),
        "identified_from_forwarded_meter_records": [list(p) for p in sorted(hits)],
        "true_positives": len(hits & truth), "false_positives": len(hits - truth),
        "false_negatives": len(truth - hits), "four_later_contact_pairs_identified": len(hits & four),
        "product_control_selected_pairs": len(control_hits),
        "familywise_separable_false_selection_bound": candidates * (2/3)**(3*per_axis),
        "familywise_bound_one_fewer_copy_per_axis": candidates * (2/3)**(3*(per_axis-1)),
    }


def run(table, runs=meter.RUNS):
    manifest = json.loads((runs / "manifest.json").read_text())
    meter.check(manifest["release"] == "20261201-versioned-v3", "The frozen named-observer study needs the v3 --runs directory from Git revision 161baf823dbdb809627b254cf5c2020964460dc2")
    spec = next(r for r in manifest["runs"] if r["level"] == 2)
    path = runs / spec["archive"]
    meter.check(digest(path.read_bytes()) == spec["archive_sha256"], "Archive digest mismatch")
    with np.load(path, allow_pickle=False) as a:
        graph, reverse, mouths, packed, archived = (
            a[key] for key in ("neighbors", "reverse", "mouths", "first_receipts", "primary_rows"))
    slot = int(np.flatnonzero(graph[LEFT] == RIGHT).item())
    loads, births, _ = meter.release(runs, spec)
    with TemporaryDirectory(prefix="rs-observer-consent-") as dirname:
        scratch = Path(dirname)
        original, withheld = replay(scratch, table or build_table(scratch), spec["seed"],
                                    graph, reverse, mouths, slot)
    meter.check(np.array_equal(archived, original), "Native source differs from archived 48-byte records")
    ports, sites, negative = native_test(graph, reverse, original, withheld, packed, births, slot)
    panel = json.loads((HERE / "free-meter.json").read_text())
    level = next(r for r in panel["runs"] if r["level"] == 2)
    return {"level": 2, "seed": spec["seed"], "archive_sha256": spec["archive_sha256"],
            "kernel_sha256": KERNEL_HASH, "table_sha256": TABLE_HASH,
            "single_history_certificates": [score_history(r, runs) for r in manifest["runs"] if r["level"] in (1, 2)],
            "native_single_history": negative, "additional_classical_meter_collection":
            meter_trial(ports, sites, loads, births, level)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, help="Optional hash-verified native acquisition table")
    parser.add_argument("--runs", type=Path, default=meter.RUNS, help="original v3 run data directory")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.table, args.runs)
    if args.verify:
        meter.check(result == json.loads((HERE / "named-observer.json").read_text()), "Receipt mismatch")
    print(json.dumps(result, indent=2))
