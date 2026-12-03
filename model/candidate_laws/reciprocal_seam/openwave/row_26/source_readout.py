"""What can exterior observers locate using a sharp-load repair?

Freeze the level-one native seed, all 80 homes and the complete booked order.
Set the hidden source to 0, 1 or 2 with all other inputs fixed. For every
receiving observer and every first-arrival threshold k, expose only stations
whose receipt lag is less than k. Choose the source anywhere in the remaining
set. Compare exterior settled-load differences, the separate unit differences,
and their signed strict transfers between two exposed endpoints. Keep every
domain, including singleton source menus and silent comparisons. The parked
service and a full exchange of a double and vacancy use the same apparatus.
The source's ordinary tagged announcement is an independent information control.


Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .exterior_source_probe import OBSERVATIONS
from ...engine import native_inputs

HERE = Path(__file__).resolve().parent
MIDDLE = HERE / "source_readout_middle.npz"
RECEIPT = HERE / "source_readout.json"
ARCHIVE_HASH = "a90b0a6d997a1832957be84ca96afca0f6112cc333c2f3d41205a05874a9987d"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def middle_runs(table, archive):
    from ...experiments.neutral_current.native_preparation import NativePreparation

    with TemporaryDirectory() as work:
        sim = NativePreparation(Path(work), table, level=int(archive["level"]), seed=int(archive["seed"]), release="20261201-coupled-v2")
        require(np.array_equal(sim.untreated, archive["primary_rows"])
                and np.array_equal(sim.graph, archive["neighbors"])
                and np.array_equal(sim.reverse, archive["reverse"])
                and sim.kernel_hash == str(archive["native_kernel_sha256"]), "Changed native calibration")
        return np.stack([sim.run({site: (1, -1, -1, -1)}) for site in range(len(sim.graph))])


def contacts(graph, reverse, reference, rows):
    """Nonzero booking depths corroborated at both ends order disjoint services."""
    times = reference[:, 8:14].copy().view("<u2")
    require(np.all(rows[..., 7:14] == reference[:, 7:14]), "Changed enrollment or service order")
    services = []
    busy = set()
    for a, slot in np.ndindex(graph.shape):
        b, other = int(graph[a, slot]), int(reverse[a, slot])
        depth = int(times[a, slot])
        require(graph[b, other] == a and reverse[b, other] == slot and times[b, other] == depth,
                "Uncorroborated booking")
        enrolled = bool(reference[a, 7] & (1 << slot) and reference[b, 7] & (1 << other))
        require(bool(depth) == enrolled, "Enrollment disagrees with depth")
        if a < b and enrolled:
            require((depth, a) not in busy and (depth, b) not in busy, "Concurrent services share an owner")
            busy.update(((depth, a), (depth, b)))
            services.append((depth, a, b, slot, other))
    return sorted(services)


def sweep(initial, services, law, observed=None):
    """Sharp records for the declared primary service; keep the transfer's orientation."""
    require(law in ("native", "parked", "exchange"), "Unknown contact law")
    state = np.array(initial, dtype=np.int16)
    require(np.array_equal(state, initial) and np.all((0 <= state) & (state <= 2)), "Invalid sharp stock")
    flux = np.zeros((*state.shape[:-1], len(services)), dtype=np.int16)
    for index, (_, a, b, slot, other) in enumerate(services):
        first, second = state[..., a].copy(), state[..., b].copy()
        strict = abs(first - second) == 2
        if observed is not None:
            require(law == "native" and np.array_equal(observed[..., a, 4+slot], first+4*second+16*strict)
                    and np.array_equal(observed[..., b, 4+other], second+4*first+16*strict),
                    "Reciprocal material comparisons disagree with the replay")
        units = np.sign(first - second) * strict * {"native": 1, "parked": 0, "exchange": 2}[law]
        flux[..., index] = units
        state[..., a] -= units
        state[..., b] += units
    require(np.array_equal(state.sum(axis=-1), np.sum(initial, axis=-1)), "Unaccounted load")
    if observed is not None:
        require(np.array_equal(state, observed[..., 1]), "A final observer seal differs")
    return state, flux


def unit_paths(services, deltas, flows):
    """Use only the two corroborated flux panels and the final reported load differences."""
    paths = []
    for source, pair in enumerate(flows):
        walks = []
        for unit, flow in enumerate(pair):
            route, seen = [], {source}
            place = source
            for idx in np.flatnonzero(flow):
                depth, a, b, _, _ = services[idx]
                require(abs(int(flow[idx])) == 1, "An elementary contrast moved more than one unit")
                sender, recipient = (a,b) if flow[idx] == 1 else (b,a)
                require(sender == place and recipient not in seen, "Broken or repeated unit trajectory")
                route.append([depth, sender, recipient])
                seen.add(recipient)
                place = recipient
            expected = np.zeros(len(flows), dtype=int)
            expected[place] = 1
            require(np.array_equal(deltas[source, unit], expected), "No matching settled unit at the route end")
            walks.append(route)
        paths.append(walks)
    return paths


def partition(words):
    """Return all equivalence classes of source labels with identical readings."""
    buckets = {}
    for source, word in words.items():
        buckets.setdefault(word, []).append(source)
    return list(buckets.values())


def survey(lags, edges, deltas, flows, details):
    totals = Counter()
    examples = []
    for collector, distances in enumerate(lags):
        for threshold in range(1, int(max(distances)) + 1):
            exposed = distances < threshold
            candidates = np.flatnonzero(~exposed)
            visible_edges = exposed[edges[:, 0]] & exposed[edges[:, 1]]
            seals = deltas[candidates][:, :, exposed].astype(np.int8)
            transfers = flows[candidates][:, :, visible_edges].astype(np.int8)
            panels = {
                "two_unit_seal": seals.sum(axis=1, dtype=np.int8),
                "ordered_unit_seals": seals,
                "ordered_seals_and_flows": np.concatenate((seals, transfers), axis=2),
            }
            totals["domains"] += 1
            totals["source_cases"] += len(candidates)
            totals["singleton_menus"] += int(len(candidates) == 1)
            if threshold == 1:
                require(exposed.sum() == 1, "The single-home reader has multiple reporters")
                totals["single_home_cases"] += len(candidates)
            groups, silent_sources = {}, {}
            for name, panel in panels.items():
                classes = partition({int(s): word.tobytes() for s, word in zip(candidates, panel, strict=True)})
                silent = np.all(panel.reshape(len(candidates), -1) == 0, axis=1)
                totals[name+"_optimal_correct"] += len(classes)
                totals[name+"_uniquely_located"] += sum(len(c) == 1 for c in classes)
                totals[name+"_silent"] += int(silent.sum())
                if threshold == 1 and name == "ordered_unit_seals":
                    totals["single_home_optimal_correct"] += len(classes)
                    totals["single_home_uniquely_located"] += sum(len(c) == 1 for c in classes)
                    totals["single_home_silent"] += int(np.all(seals == 0, axis=(1, 2)).sum())
                groups[name] = classes
                if details:
                    silent_sources[name] = candidates[silent].tolist()
            if details:
                examples.append({"receiver": collector, "threshold": threshold,
                                 "classes": groups, "silent_sources": silent_sources})
    return dict(totals), examples


def run(archive, middle, details=False):
    n = len(archive["primary_rows"])
    data = np.stack((archive["rows"][0,:,0], middle, archive["rows"][0,:,1]), axis=1)
    require(data.dtype == np.uint8 and data.shape == (80, 3, 80, 48), "Missing source, owner or preparation")
    primary = archive["primary_rows"]
    initial = data[..., 0]
    expected = np.broadcast_to(primary[:,0], initial.shape).copy()
    expected[np.arange(n), :, np.arange(n)] = [0,1,2]
    require(np.array_equal(initial, expected), "A hidden source or reference home was changed")
    for s, stock in enumerate(primary[:,0]):
        require(np.array_equal(data[s, int(stock)], primary), "The matching arm failed the untreated control")
    graph, reverse = archive["neighbors"], archive["reverse"]
    for triplet in data:
        for arm in triplet:
            native_inputs(graph, reverse, arm)
    reports = archive["histories"][0]
    reference = archive["first_receipts"]
    require(np.all(reference != 65535) and np.all(reports & 0xfff3 == reference & 0xfff3)
            and np.all(((reports >> 2) & 3) == initial[:, (0,2), None, :]), "Incorrect announced-source control")
    require(np.array_equal(reference >> 4 == 0, np.eye(n, dtype=bool)), "An observer lacks a unique home")
    announced = (reports[:, 0] & 12) != (reports[:, 1] & 12)
    require(np.all(announced.sum(axis=-1) == 1)
            and np.all(announced.argmax(axis=-1) == np.arange(n)[:, None]), "Announced source is ambiguous")
    services = contacts(graph, reverse, primary, data)
    edges = np.array([[a,b] for _,a,b,_,_ in services])
    results = {}
    for law in ("native", "parked", "exchange"):
        settled, flux = sweep(initial, services, law, data if law == "native" else None)
        delta, flows = np.diff(settled, axis=1), np.diff(flux, axis=1)
        counts, groups = survey(reference >> 4, edges, delta, flows, details)
        record = {"survey": counts, "unit_contrasts_with_negative_excess": int(np.any(delta < 0, axis=-1).sum())}
        if law == "native":
            paths = unit_paths(services, delta, flows)
            lengths = Counter(len(p) for paths_at_source in paths for p in paths_at_source)
            record["unit_route_lengths"] = {str(k): lengths[k] for k in sorted(lengths)}
            record["changed_end_homes"] = sum(bool(p) for paths_at_source in paths for p in paths_at_source)
            record["separate_unit_destinations"] = sum(
                (a[-1][2] if a else s) != (b[-1][2] if b else s) for s,(a,b) in enumerate(paths))
            if details:
                record["paths_by_source"] = paths
        if details:
            record["all_partitions"] = groups
        results[law] = record
    return {"sphere": n, "seed": int(archive["seed"]), "booked_seams": len(services),
            "registered_outer_arm_archive_sha256": ARCHIVE_HASH,
            "complete_middle_rows_sha256": sha256(middle.tobytes()).hexdigest(),
            "source_announced_correct": results["native"]["survey"]["source_cases"], "laws": results}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--tables", type=Path, help="Re-execute every middle preparation with the native kernel")
    cli.add_argument("--verify", action="store_true", help="Compare the complete summary with its deposit")
    cli.add_argument("--details", action="store_true", help="Emit all labelled paths and indistinguishable groups")
    args = cli.parse_args()
    require(not (args.verify and args.details), "Choose a summary check or the complete set of observations")
    require(sha256(OBSERVATIONS.read_bytes()).hexdigest() == ARCHIVE_HASH, "Observation archive differs")
    with np.load(OBSERVATIONS, allow_pickle=False) as archive, np.load(MIDDLE, allow_pickle=False) as middle:
        records = middle["rows"]
        if args.tables:
            require(np.array_equal(middle_runs(args.tables, archive), records), "The 80 middle runs differ")
        result = json.dumps(run(archive, records, args.details), indent=2) + "\n"
    if args.verify:
        require(result == RECEIPT.read_text(encoding="utf-8"), "Source readout receipt differs")
        print("Verified 160 unit interventions, all observer panels and competing laws.")
    else:
        print(result, end="")
