"""Enumerate the booked v3 pulse menu and all downstream material observers.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from ...experiments.neutral_current.native_preparation import NativePreparation, TABLE_HASH, build_table
from ...particles.source_intervention import journals
from .run import RUNS


HERE = Path(__file__).resolve().parent
OWN_FIELDS = np.array([29, 30, 31, 32, 33, 35, 36, 40, 41, 42, 43])


def replay(native, settings):
    """Run the same audited native interface on a dense matrix of authorized settings."""
    rows = np.empty_like(native.untreated)
    result = native.replay(native.table_path, len(rows), native.seed, native.graph.ctypes.data,
                           native.reverse.ctypes.data, native.ports.ctypes.data,
                           settings.ctypes.data, rows.ctypes.data)
    if result:
        raise RuntimeError("Native preparation failed")
    return rows


def reconstruct(idle, current, native, sources):
    """Predict whole receiving rows from measured source outputs and the recorded booking."""
    predicted = idle.copy()
    predicted[np.ix_(sources, OWN_FIELDS)] = current[np.ix_(sources, OWN_FIELDS)]
    formed = idle[sources, 2] == 2
    slots = idle[sources, 23]
    dest = native.graph[sources, slots]
    incoming = native.reverse[sources, slots]
    raw = np.where(formed, current[sources, 35] & 1, current[sources, 31])
    corrected = np.where(formed, current[sources, 36] & 1, current[sources, 32])
    predicted[dest, 37 + incoming] = np.where(formed, 16, 8) | (raw << 1) | corrected
    paired = sources[formed]
    partners = native.graph[paired, idle[paired, 3]]
    predicted[partners, 46] = (current[paired, 35] >> 1) | ((current[paired, 36] >> 1) << 1)
    return predicted


def count_first_routes(native, archive):
    """Check every originating load and every equally early supplying port in the archive."""
    base = native.untreated
    route_counts = np.zeros(4, dtype=np.int64)
    witness = None
    for owner, receipts in enumerate(archive):
        reached = receipts != 65535
        nonlocal_read = reached.copy()
        nonlocal_read[owner] = False
        if not np.array_equal((receipts[reached] >> 2) & 3, base[reached, 0]):
            raise ValueError("An arriving sharp value differs from its originating observation")
        versions = receipts >> 4
        incoming = np.zeros((3, len(base)), dtype=bool)
        for slot, peer in enumerate(native.graph[owner]):
            if (base[owner,4+slot] >> 4) in (0, 1):
                earlier = archive[peer]
                incoming[slot] = nonlocal_read & (earlier != 65535) & (versions == (earlier >> 4) + 1)
        multiplicity = incoming.sum(axis=0)
        if (np.any(multiplicity[nonlocal_read] == 0) or
                not np.array_equal(np.argmax(incoming, axis=0)[nonlocal_read], (receipts[nonlocal_read] & 3))):
            raise ValueError("Selected incoming route differs from the enrolled first arrival")
        route_counts += np.bincount(multiplicity[nonlocal_read], minlength=4)
        if witness is None:
            shared = np.flatnonzero((multiplicity >= 2) & (base[:,0] != 0))
            if len(shared):
                origin = shared[0]
                slots = np.flatnonzero(incoming[:,origin])
                witness = dict(receiver=owner, origin=int(origin), version=int(versions[origin]),
                               suppliers=native.graph[owner, slots].tolist(), supplying_slots=slots.tolist(),
                               selected_slot=int(receipts[origin]&3), recorded_load=int(base[origin,0]))
    return dict(entries_with_one_two_three_equally_early_suppliers=route_counts[1:].tolist(),
                named_multiple_route_arrival=witness)


def change_sharp_preparations(native, archive):
    """Test all one-site changes of the three sharp loads, including booking-mediated effects."""
    base = native.untreated
    owners = len(base)
    settings = np.full((owners, 4), -1, dtype=np.int16)
    counts = dict(alternatives=0, remote_primary_load_changes=0, remote_terminal_status_changes=0,
                  remote_booked_copy_changes=0, remote_copy_comparisons_with_same_present_stock_class=0,
                  remote_same_class_copy_bit_changes=0, changes_to_remote_formed_partner_bits_with_same_present_axis=0,
                  unreachable_receivers_with_changed_booked_copy=0, furthest_enrolled_distance_with_changed_copy=0)
    witness = None
    for origin in range(owners):
        reachable = archive[:,origin] != 65535
        distances = archive[:,origin] >> 4
        remote = reachable & (distances >= 2)
        for value in range(3):
            if value == base[origin,0]:
                continue
            settings[origin,0] = value
            arm = replay(native, settings)
            settings[origin,0] = -1
            if (arm[origin,0] != value or np.count_nonzero(arm[:,0] != base[:,0]) != 1 or
                    not np.array_equal(arm[:,7],base[:,7]) or
                    not np.array_equal(arm[:,8:14],base[:,8:14]) or
                    not np.array_equal(arm[:,4:7] >> 4 == 3, base[:,4:7] >> 4 == 3)):
                raise ValueError("Changed sharp preparation altered journal routing")
            old, new = base[:,37:40], arm[:,37:40]
            changed_slots = old != new
            changed = np.any(changed_slots,axis=1)
            same_class = (old != 255) & ((old >> 2) == (new >> 2))
            counts["alternatives"] += 1
            counts["remote_primary_load_changes"] += int(np.count_nonzero(remote & (base[:,1] != arm[:,1])))
            counts["remote_terminal_status_changes"] += int(np.count_nonzero(remote & (base[:,22] != arm[:,22])))
            counts["remote_booked_copy_changes"] += int(np.count_nonzero(remote & changed))
            counts["remote_copy_comparisons_with_same_present_stock_class"] += int(np.count_nonzero(
                remote[:,None] & same_class))
            counts["remote_same_class_copy_bit_changes"] += int(np.count_nonzero(
                remote[:,None] & same_class & changed_slots))
            counts["changes_to_remote_formed_partner_bits_with_same_present_axis"] += int(np.count_nonzero(
                remote & (arm[:,45] != 255) & (arm[:,45] == base[:,45]) & (arm[:,46] != base[:,46])))
            counts["unreachable_receivers_with_changed_booked_copy"] += int(np.count_nonzero(~reachable & changed))
            stations = np.flatnonzero(changed & remote)
            if len(stations):
                receiver = int(stations[np.argmax(distances[stations])])
                distance = int(distances[receiver])
                if distance > counts["furthest_enrolled_distance_with_changed_copy"]:
                    counts["furthest_enrolled_distance_with_changed_copy"] = distance
                    witness = dict(source=origin, original_load=int(base[origin,0]), altered_load=value,
                                   receiver=receiver, enrolled_distance=distance,
                                   incoming_slots_before=old[receiver].tolist(), incoming_slots_after=new[receiver].tolist(),
                                   changed_slot_suppliers=native.graph[receiver,changed_slots[receiver]].tolist(),
                                   settled_payload_at_suppliers_before=base[native.graph[receiver,changed_slots[receiver]],2].tolist(),
                                   settled_payload_at_suppliers_after=arm[native.graph[receiver,changed_slots[receiver]],2].tolist(),
                                   supplier_terminal_status_before=base[native.graph[receiver,changed_slots[receiver]],22].tolist(),
                                   supplier_terminal_status_after=arm[native.graph[receiver,changed_slots[receiver]],22].tolist())
    counts["furthest_witness"] = witness
    return counts


def level_search(work, table, level):
    native = NativePreparation(work, table, release="20261201-coupled-v2")
    manifest = json.loads((RUNS/"manifest.json").read_text())
    entry = next(r for r in manifest["runs"] if r["level"] == level)
    path = RUNS/entry["archive"]
    if sha256(path.read_bytes()).hexdigest() != entry["archive_sha256"] or entry["seed"] != native.seed:
        raise ValueError("Registered sphere or seed changed")
    with np.load(path, allow_pickle=False) as stored:
        native.graph = np.ascontiguousarray(stored["neighbors"], dtype="<u4")
        native.reverse = np.ascontiguousarray(stored["reverse"], dtype="u1")
        native.ports = np.ascontiguousarray(stored["mouths"], dtype="u1")
        base = native.run({})
        native.untreated = base
        native.untreated_hash = sha256(base.tobytes()).hexdigest()
        if native.untreated_hash != entry["primary_rows_sha256"] or not np.array_equal(base, stored["primary_rows"]):
            raise ValueError("Re-executed material differs from the archived sphere")
        archive = stored["first_receipts"]
    n = len(base)
    sources = np.flatnonzero(base[:, 22] == 1)
    formed = base[sources, 2] == 2
    held = ~formed
    slots = base[sources, 23]
    dest = native.graph[sources, slots]
    incoming = native.reverse[sources, slots]
    partners = native.graph[sources[formed], base[sources[formed], 3]]
    # The contacted endpoints and passive references are native one-hop peers.
    versions = archive[:, sources]
    reachable = versions != 65535
    depth = versions >> 4
    far = ((depth >= 2) & reachable).sum(axis=0)
    if not np.all(archive[dest, sources] >> 4 == 1) or not np.all(archive[partners, sources[formed]] >> 4 == 1):
        raise ValueError("A booked receiving endpoint has no direct enrolled report link")
    menu_size = np.where(formed, 156, 156 * 24)
    changed_copies = np.zeros(len(sources), dtype=np.int64)
    changed_partners = np.zeros(len(partners), dtype=np.int64)
    changed_clocks = np.zeros(len(sources), dtype=np.int64)
    single_runs = 0
    named = None
    largest_alternate = None
    for blade in range(24):
        settings = np.full((n, 4), -1, dtype=np.int16)
        settings[sources, 1] = 0
        settings[sources[held], 2] = blade
        idle = replay(native, settings)
        for trial in range(1, 157):
            settings[sources, 1] = trial
            arm = replay(native, settings)
            expected = reconstruct(idle, arm, native, sources)
            if not np.array_equal(arm, expected):
                raise ValueError("An observer recorded a pulse outside its predicted local source and receipts")
            diff_copy = arm[dest, 37 + incoming] != idle[dest, 37 + incoming]
            relevant = held | (blade == 0)
            changed_copies += diff_copy & relevant
            changed_clocks += (arm[sources, 33] != idle[sources, 33]) & relevant
            if blade == 0:
                changed_partners += arm[partners, 46] != idle[partners, 46]

            if level == 2:
                # Test each source separately against all 320 complete rows. Independent
                # auditor above uses simultaneous trials with disjoint receiving fields.
                settings[sources, 1] = 0
                for pos in np.flatnonzero(relevant):
                    source = sources[pos]
                    settings[source, 1] = trial
                    single = replay(native, settings)
                    expected = reconstruct(idle, arm, native, sources[pos:pos+1])
                    if not np.array_equal(single, expected):
                        raise ValueError(f"Single-source replay differs at source {source}, trial {trial}, analyzer {blade}")
                    single_runs += 1
                    settings[source, 1] = 0
                if diff_copy.any() and named is None:
                    pos = int(np.flatnonzero(diff_copy)[0])
                    source, receiver = int(sources[pos]), int(dest[pos])
                    eligible = np.flatnonzero(reachable[:, pos])
                    distant = int(eligible[np.argmax(depth[eligible, pos])])
                    settings[source, 1] = trial
                    witness = replay(native, settings)
                    settings[source, 1] = 0
                    column = 37 + incoming[pos]
                    named = dict(source=source, booked_receiver=receiver, source_trial=trial,
                                 held_code_analyzer=blade if held[pos] else None,
                                 changed_material_owners=np.flatnonzero(np.any(witness != idle, axis=1)).tolist(),
                                 booked_receiver_raw_corrected_bits=[
                                     [int((r[receiver,column] >> 1) & 1), int(r[receiver,column] & 1)]
                                     for r in (idle, witness)],
                                 most_distant_reachable_receiver=distant,
                                 distant_receiver_report_version=int(depth[distant, pos]),
                                 distant_receiver_original_load=int((archive[distant,source] >> 2) & 3),
                                 distant_receiver_material_changed=bool(np.any(witness[distant] != idle[distant])))
                    largest_alternate = witness
    # Change the independent phase control on every acquired source. All effects,
    # including the controls with a sign copied by the instrument, are counted.
    opposite = [native.run({int(s): (-1, -1, -1, sign) for s in sources}) for sign in (0, 1)]
    phase_changes = opposite[0] != opposite[1]
    phase_changes[sources, 44] = False
    if phase_changes.any():
        raise ValueError("A signed-collar comparison changed another recorded field")
    # These byte-level predictions validated the earlier immutable journal inputs
    # on every group and every directly replayed level-2 intervention. Execute
    # the all-observer scheduler independently on a pulse arm and on both phases.
    if level == 2:
        exe = work / "scheduled"
        subprocess.run(["c++", "-O3", "-std=c++17", RUNS / "scheduled.cpp", "-o", exe], check=True)
        for r in [base, largest_alternate, *opposite]:
            if not np.array_equal(journals(native, r, exe, work)[0], archive):
                raise ValueError("Complete journals differ from the registered history")
    return dict(level=level, owners=n, seed=native.seed, material_sha256=native.untreated_hash,
                kernel_sha256=native.kernel_hash, journal_sha256=sha256(archive.tobytes()).hexdigest(),
                reachable_journal_entries=int(np.count_nonzero(archive != 65535)),
                acquired_sources=len(sources), held_sources=int(held.sum()), formed_sources=int(formed.sum()),
                distinct_formed_axis_pairs_present=int(len(np.unique(base[sources[formed],34]))),
                booked_comparisons=int(menu_size.sum()), group_nonidle_runs=156*24,
                additional_one_source_nonidle_runs=single_runs, receiver_rows_per_one_source_run=n,
                source_settings_with_changed_clock_reading=int(changed_clocks.sum()),
                source_settings_with_changed_booked_copy=int(changed_copies.sum()),
                held_sources_with_changed_booked_copy=int(np.count_nonzero(changed_copies[held])),
                formed_sources_with_changed_booked_copy=int(np.count_nonzero(changed_copies[formed])),
                formed_sources_with_changed_passive_read=int(np.count_nonzero(changed_partners)),
                formed_settings_with_changed_passive_read=int(changed_partners.sum()),
                reachable_remote_source_receiver_setting_comparisons=int(far @ menu_size),
                remote_comparisons_after_changed_booked_copy=int(far @ changed_copies),
                enrolled_remote_material_changes=0,
                phase_settings_tested=len(sources)*2,
                local_reunion_bits_changed_on_sign_reversal=int(np.count_nonzero(
                    ((opposite[0][sources,44] ^ opposite[1][sources,44]) & 4))),
                independent_phase_receiver_changes=0, pulse_or_phase_journal_changes=0,
                named_pulse_control=named, journal_arrivals=count_first_routes(native, archive),
                sharp_load_changes=change_sharp_preparations(native, archive))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path)
    parser.add_argument("--output", type=Path, default=HERE/"photon-search.json")
    args = parser.parse_args()
    with TemporaryDirectory() as folder:
        work = Path(folder)
        table = args.tables or build_table(work)
        results = []
        for level in range(1, 5):
            local = work / f"level{level}"
            local.mkdir()
            result = level_search(local, table, level)
            results.append(result)
            print(f"Level {level}: {result['booked_comparisons']:,} source settings checked", flush=True)
    args.output.write_text(json.dumps(dict(release="20261201-versioned-v3",
        table_sha256=TABLE_HASH, method="Full native held-stock menu, formed-stock realized Pauli axes, fixed native draws; grouped trials with observed endpoints and full independent one-source enumeration on Level 2.",
        remote_definition="Enrolled graph distance at least two, with the originating sharp report reachable.", levels=results), indent=2)+"\n")


if __name__ == "__main__":
    main()
