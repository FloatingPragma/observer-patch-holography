"""Source-switched material transfer, probe routing and clocks on the complete v3 sphere.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
from model.candidate_laws.reciprocal_seam_history.source import archived_run_path
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parent
RECEIPT = ROOT / "exterior-source-probe.json"
OBSERVATIONS = ROOT / "exterior-source-observations.npz"


def routes(graph, history):
    """Trace only the supplier named in each first receipt, through its earlier version."""
    paths = {}
    for receiver, origin in np.ndindex(history.shape):
        if receiver == origin or history[receiver, origin] == 65535:
            continue
        path = [receiver]
        while path[-1] != origin:
            word = int(history[path[-1], origin])
            peer = int(graph[path[-1], word & 3])
            supplied = int(history[peer, origin])
            if (supplied >> 4) + 1 != word >> 4 or (supplied & 12) != (word & 12):
                raise ValueError("Supplier failed to corroborate the recorded arrival")
            path.append(peer)
        paths[receiver, origin] = path
    return paths


def transfers(graph, reverse, rows):
    """Return each agreed strict seam service once, oriented from double to vacant."""
    result = set()
    for donor, slot in zip(*np.nonzero((rows[:, 4:7] >> 4 == 1) & (rows[:, 4:7] & 3 == 2))):
        receiver = int(graph[donor, slot])
        if rows[donor, 4 + slot] != 18 or rows[receiver, 4 + reverse[donor, slot]] != 24:
            raise ValueError("Strict donor and receiver failed to corroborate the transfer")
        result.add((int(donor), receiver))
    active_ends = [v for edge in result for v in edge]
    if len(set(active_ends)) != len(active_ends) or 2 * len(result) != int((rows[:, 4:7] >> 4 == 1).sum()):
        raise ValueError("An endpoint reports multiple strict exchanges or lacks a receipt")
    # Every other enrolled service is quiet. Recover each settled change from
    # independent reciprocal pre-service receipts and compare to that owner's seal.
    flux = np.zeros(len(rows), dtype=int)
    for donor, receiver in result:
        flux[donor] -= 1
        flux[receiver] += 1
    if not np.array_equal(flux, rows[:, 1].astype(int) - rows[:, 0].astype(int)):
        raise ValueError("A local change of recorded inventory lacks its corroborated flux")
    return result


def observer_clock(row):
    return {"exposure": [int.from_bytes(row[i:i+2].tobytes(), "little") for i in (40, 42)],
            "quadratures": int(row[33])}


def acquire_pair(native, work, exe, center, counter, journals):
    rows, histories, commits = [], [], []
    for setting in (0, 2):
        overrides = {center: (setting, -1, -1, -1)}
        if counter is not None:
            overrides[counter] = (2 - setting, -1, -1, -1)
        arm = native.run(overrides)
        history, count = journals(native, arm, exe, work)
        rows.append(arm)
        histories.append(history)
        commits.append(count)
    return rows, histories, commits


def read_pair(graph, reverse, reference, baseline_paths, center, counter, guide, rows, histories, commits):
    n = len(reference)
    sources = {center} if counter is None else {center, counter}
    left, right = rows
    low, high = histories
    prepared = set(np.flatnonzero(left[:, 0] != right[:, 0]))
    if tuple(int(arm[center, 0]) for arm in rows) != (0, 2):
        raise ValueError("Center is missing its zero-to-double preparation")
    inventory_delta = int(right[:, 0].sum()) - int(left[:, 0].sum())
    if inventory_delta != (2 if counter is None else 0):
        raise ValueError("Cohort failed its total-inventory control")
    if counter is not None and tuple(int(arm[counter, 0]) for arm in rows) != (2, 0):
        raise ValueError("Distant counter-source lacks its reciprocal intervention")
    if prepared != sources or any(low[s, s] & 12 == high[s, s] & 12 for s in sources):
        raise ValueError("Home preparations or consensus facts failed to verify the source intervention")
    if not np.array_equal(left[:, 7:14], right[:, 7:14]):
        raise ValueError("Booked seam enrollment or service schedule changed")
    paths = []
    for history, arm in zip(histories, rows):
        if not np.all(((history >> 2) & 3) == arm[:, 0][None, :]):
            raise ValueError("A propagated source reading disagrees with its preparation")
        # Reuse already traced supplier chains only when all versions AND slots
        # coincide everywhere. This also verifies the records on each interior leg.
        paths.append(baseline_paths if np.all((history & 0xfff3) == (reference & 0xfff3))
                     else routes(graph, history))
    low_paths, high_paths = paths
    exterior = np.ones(n, dtype=bool)
    exterior[list(sources)] = False
    prepared_detector = exterior & (left[:, 22] == 1) & (right[:, 22] == 1)
    same_setting = prepared_detector & np.all(left[:, 23:31] == right[:, 23:31], axis=1)
    exposure_changed = np.any(left[:, 40:44] != right[:, 40:44], axis=1)
    hand_changed = left[:, 33] != right[:, 33]
    a, b = [transfers(graph, reverse, arm) for arm in rows]
    range_to_source = reference[:, center].astype(int) >> 4
    ranges = reference[:, sorted(sources)].astype(int) >> 4
    nearest = ranges.min(axis=1)
    exterior_changes = []
    for kind, edges in (("removed", a-b), ("added", b-a)):
        for donor, receiver in sorted(edges):
            if not exterior[donor] or not exterior[receiver]:
                continue
            rd, rr = map(int, range_to_source[[donor, receiver]])
            exterior_changes.append([kind, donor, receiver, rd, rr, int(min(nearest[donor], nearest[receiver]))])
    third_party = [(r, o) for r, o in baseline_paths if exterior[r] and exterior[o]]
    transit = [(r, o) for r, o in third_party if center in baseline_paths[r, o][1:-1]
               and (counter is None or counter not in baseline_paths[r, o])]
    # The comparison includes every supplier. A common first slot at the destination
    # alone could hide a changed route farther upstream.
    def changed(p):
        r, o = p
        return (low[r, o] != high[r, o]
                or low_paths.get(p) != high_paths.get(p))
    counts = Counter()
    counts["local_inventory_continuity_checks"] = 2 * n
    counts["third_party_receipts"] = len(third_party)
    counts["third_party_changed"] = sum(int(changed(p)) for p in third_party)
    counts["third_party_transits"] = len(transit)
    counts["transits_changed"] = sum(int(changed(p)) for p in transit)
    counts["exterior_both_booked"] = int(prepared_detector.sum())
    counts["exterior_matched_clocks"] = int(same_setting.sum())
    counts["matched_exposure_changes"] = int((same_setting & exposure_changed).sum())
    counts["matched_quadrature_changes"] = int((same_setting & hand_changed).sum())
    counts["exterior_booking_changes"] = int((exterior & ((left[:, 22] == 1) != (right[:, 22] == 1))).sum())
    counts["exterior_settled_load_changes"] = int((exterior & (left[:, 1] != right[:, 1])).sum())
    counts["exterior_transfer_changes"] = len(exterior_changes)
    counts["source_incident_transfer_changes"] = sum(center in e for e in (a ^ b))
    counts["observations_of_center_sharp_change"] = int(((low[:, center] & 12) != (high[:, center] & 12)).sum())
    result = {"center": center, "counter": counter, "counts": dict(counts),
              "inventory_totals": [int(arm[:, 0].sum()) for arm in rows],
              "productive_updates": commits, "exterior_transfers": exterior_changes,
              "strict_transfers_per_arm": [len(a), len(b)],
              "strict_transfers_center": [sorted(e for e in edges if center in e) for edges in (a,b)]}
    if counter is None:
        # Measured net outward inventory across a receiver-defined cut, from
        # agreed transfers at its two endpoints. Exclude the trivial full-sphere cut.
        cuts = []
        for radius in range(int(range_to_source.max())):
            cut_flux = [sum(int(range_to_source[i] <= radius) - int(range_to_source[j] <= radius)
                            for i, j in arm) for arm in (a, b)]
            cuts.append(cut_flux[1] - cut_flux[0])
        result["outward_flux_contrast_per_enrolled_shell"] = cuts
    if transit:
        p = max(transit, key=lambda p: (len(baseline_paths[p]), p))
        result["longest_transit"] = {"receiver": p[0], "origin": p[1],
            "routes_receiver_to_origin": [arm[p] for arm in (low_paths, high_paths)],
            "reported_words": [int(arm[p]) for arm in histories]}
    if center in (guide[1], guide[-2]) and counter is None:
        result["ranged_guide_endpoints"] = [{"owner": r,
            "first_source_word": [int(arm[r,center]) for arm in histories],
            "source_to_owner_recorded_hops": int(range_to_source[r]),
            "terminal_booking_status": [int(arm[r,22]) for arm in rows],
            "hands_if_booked": [observer_clock(arm[r]) if arm[r,22] == 1 else None for arm in rows]}
            for r in (guide[0], guide[-1])]
    return result


def derive(bundle):
    graph, reverse = bundle["neighbors"], bundle["reverse"]
    baseline, untreated = bundle["first_receipts"], bundle["primary_rows"]
    guide = list(map(int, bundle["guide"]))
    paths = routes(graph, baseline)
    alternate = bundle["alternate_enrollment_history"]
    if not np.array_equal(alternate.diagonal(), baseline.diagonal()):
        raise ValueError("Enrollment sensitivity control changed the source inventories")
    if not np.array_equal(untreated[:, 0], (baseline.diagonal() >> 2) & 3):
        raise ValueError("Baseline home facts differ from their recorded preparations")
    alternate_paths = routes(graph, alternate)
    shared = set(paths) & set(alternate_paths)
    if not shared or len(baseline) != len(alternate):
        raise ValueError("Alternate enrollment has no comparable routes")
    held = np.flatnonzero(untreated[:,22] == 1)
    control = bundle["clock_control"]
    ctrl = {"booked": len(held),
        "changed_exposures": int(np.any(control[0][held,40:44] != control[1][held,40:44], axis=1).sum()),
        "changed_quadrature_words": int((control[0][held,33] != control[1][held,33]).sum())}
    alt = {"seed": int(bundle["alternate_seed"]), "compared_receiver_origin_pairs": len(shared),
           "changed_first_arrival_version": sum(int((baseline[p] >> 4) != (alternate[p] >> 4)) for p in shared),
           "changed_ingress_slot": sum(int((baseline[p] & 3) != (alternate[p] & 3)) for p in shared),
           "changed_route": sum(paths[p] != alternate_paths[p] for p in shared)}
    data = {}
    for d, design in enumerate(("single_source", "fixed_total_swap")):
        trials, shells, totals, directions = [], Counter(), Counter(), Counter()
        for center in range(len(baseline)):
            counter = None if d == 0 else int(np.argmax(baseline[:,center] >> 4))
            trial = read_pair(graph, reverse, baseline, paths, center, counter, guide,
                              bundle["rows"][d,center], bundle["histories"][d,center],
                              list(map(int, bundle["commits"][d,center])))
            totals.update(trial["counts"])
            for kind, donor, receiver, rd, rr, nearest in trial["exterior_transfers"]:
                shells[nearest] += 1
                sign = "inward" if rr < rd else "outward" if rr > rd else "same_shell"
                directions[kind + "_" + sign] += 1
            trials.append(trial)
        data[design] = {"pairs": len(trials), "sums": dict(totals),
                        "exterior_changes_by_hops_to_nearest_switched_source": dict(sorted(shells.items())),
                        "exterior_orientations_measured_from_center": dict(sorted(directions.items())),
                        "trials": trials}
    single = data["single_source"]
    cuts = [trial["outward_flux_contrast_per_enrolled_shell"] for trial in single["trials"]]
    single["outward_flux_contrasts"] = [{"enrolled_hops": k, "nontrivial_cuts": len(values),
        "nonzero_flux_contrasts": sum(v != 0 for v in values), "net_outward_contrast": sum(values)}
        for k in range(max(map(len, cuts))) if (values := [x[k] for x in cuts if len(x) > k])]
    return {"level": int(bundle["level"]), "owners": len(baseline), "seed": int(bundle["seed"]),
            "archive_sha256": str(bundle["archive_sha256"]),
            "baseline_journal_sha256": sha256(baseline.tobytes()).hexdigest(),
            "native_output_sha256": sha256(untreated.tobytes()).hexdigest(),
            "native_kernel_sha256": str(bundle["native_kernel_sha256"]),
            "probability_table_sha256": str(bundle["probability_table_sha256"]),
            "baseline_productive_updates": int(bundle["baseline_updates"]),
            "selected_ranging_guide": guide, "positive_clock_control": ctrl,
            "positive_enrollment_control": alt, "experiments": data}


def acquire(work, table):
    from ...experiments.neutral_current.native_preparation import CANDIDATE, NativePreparation, TABLE_HASH, build_table
    from ...particles.source_intervention import journals
    from ...spacetime.radial_acquisition import selected_route

    runs = CANDIDATE / "runs"
    archive = archived_run_path("level1-seed2026120113.npz")
    table = table or build_table(work)
    with np.load(archive, allow_pickle=False) as saved:
        native = NativePreparation(work, table, level=int(saved["level"]), seed=int(saved["seed"]), release="20261201-coupled-v2")
        reference = saved["first_receipts"]
        for actual, expected in ((native.untreated, saved["primary_rows"]), (native.graph, saved["neighbors"]),
                                 (native.reverse, saved["reverse"])):
            if not np.array_equal(actual, expected):
                raise ValueError("Published native preparation changed")
    exe = work / "scheduled"
    subprocess.run(["c++", "-std=c++17", "-O3", runs / "scheduled.cpp", "-o", exe], check=True)
    baseline, baseline_updates = journals(native, native.untreated, exe, work)
    if not np.array_equal(baseline, reference) or np.any(reference == 65535):
        raise ValueError("Registered closed-sphere history differs or has disconnected owners")
    guide = list(map(int, selected_route(native.graph, native.untreated, reference)))
    held = list(map(int, np.flatnonzero(native.untreated[:,22] == 1)))
    control = [native.run({r: (-1,trial,-1,-1) for r in held}) for trial in (1, 2)]
    # Different native ballots/enrollments, but the same topology and home material.
    control_work = work / "alternate"
    control_work.mkdir()
    alternate = NativePreparation(control_work, table, level=1, seed=native.seed + 1, release="20261201-coupled-v2")
    alternate_rows = alternate.run({r:(int(v),-1,-1,-1) for r,v in enumerate(native.untreated[:,0])})
    alternate_history, _ = journals(alternate, alternate_rows, exe, work)
    n = len(baseline)
    rows = np.empty((2,n,2,n,48), dtype=np.uint8)
    histories = np.empty((2,n,2,n,n), dtype="<u2")
    commits = np.empty((2,n,2), dtype="<u4")
    for design in (0,1):
        for center in range(n):
            counter = None if design == 0 else int(np.argmax(baseline[:,center] >> 4))
            rows[design,center], histories[design,center], commits[design,center] = acquire_pair(
                native, work, exe, center, counter, journals)
    return dict(neighbors=native.graph, reverse=native.reverse, primary_rows=native.untreated,
                first_receipts=baseline, seed=native.seed, level=1, guide=guide, baseline_updates=baseline_updates,
                alternate_seed=alternate.seed, alternate_enrollment_history=alternate_history,
                clock_control=control, rows=rows, histories=histories, commits=commits,
                native_kernel_sha256=native.kernel_hash, probability_table_sha256=TABLE_HASH,
                archive_sha256=sha256(archive.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, help="Use the existing checksum-verified production table")
    parser.add_argument("--audit", action="store_true", help="Recompute statistics from deposited observer receipts")
    parser.add_argument("--verify", action="store_true", help="Compare native regeneration to the deposit")
    args = parser.parse_args()
    if args.audit:
        with np.load(OBSERVATIONS, allow_pickle=False) as saved:
            bundle = {k: saved[k] for k in saved}
    else:
        with TemporaryDirectory() as tmp:
            bundle = acquire(Path(tmp), args.tables)
    results = derive(bundle)
    if args.verify or args.audit:
        if json.loads(json.dumps(results)) != json.loads(RECEIPT.read_text()):
            raise SystemExit("Replay differs from the deposited observations")
        if args.verify and not args.audit:
            with np.load(OBSERVATIONS, allow_pickle=False) as saved:
                if set(saved) != set(bundle) or any(not np.array_equal(v, saved[k]) for k, v in bundle.items()):
                    raise SystemExit("Native regeneration differs from the deposited observer records")
        print("Verified both complete source-switch experiments and their two sensitivity controls.")
    else:
        np.savez_compressed(OBSERVATIONS, **bundle)
        RECEIPT.write_text(json.dumps(results, indent=1) + "\n")
    for design, experiment in results["experiments"].items():
        print(design, json.dumps(experiment["sums"], sort_keys=True))
