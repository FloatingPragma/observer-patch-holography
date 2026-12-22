"""Infer a one-defect polarization from two independent observers' SWAP records."""
import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser.__main__ import overlap_records, rank_one

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "observer_histories.json"
PAIR_RECORD = HERE.parents[2] / "candidate_laws/mamenas_visser/openwave/row_04/results.json"
WAITS = (0, 37, 150)
BOOKING_SHOTS = 4096
PROBE_SHOTS = 2**22
RESOLUTION = .10
SEED = 45367
EDGES = tuple(ordered for edge in law.LABELLING for ordered in (edge, edge[::-1]))
PROBES = ("circular", "real_axes")


def preparations(rng):
    x, y, z = np.eye(3)

    def elliptic(j):
        major = np.sqrt((1 + np.sqrt(j)) / 2)
        minor = np.sqrt((1 - np.sqrt(j)) / 2)
        return rank_one(major * x + 1j * minor * y, sector=1)

    circular = elliptic(0.)
    axis = rank_one(x, sector=1)
    weights, branches = zip(*(law.lueders(circular, p) for p in (axis, np.eye(6) - axis)), strict=True)
    clicks = rng.multinomial(PROBE_SHOTS, weights)
    starts = {"source off": law.SECTORS[0] / 3,
              "circular plus": circular, "circular minus": circular.conj(),
              "ellipse one quarter": elliptic(.25), "ellipse one half": elliptic(.5),
              "ellipse three quarters": elliptic(.75), "linear x": axis,
              "linear z": rank_one(z, sector=1), "uniform triplet": law.SECTORS[1] / 3,
              "equal circular mixture": (circular + circular.conj()) / 2,
              "axis click committed": branches[0], "axis refusal committed": branches[1],
              "axis outcome forgotten": sum(w * b for w, b in zip(weights, branches, strict=True))}
    return starts, {"axis_click": int(clicks[0]), "axis_refusal": int(clicks[1])}


def reference_stocks(instrument):
    if instrument == "circular":
        axes = np.eye(3)
        return [rank_one((axes[(k + 1) % 3] + sign * 1j * axes[(k + 2) % 3]) / np.sqrt(2), sector=1)
                for k in range(3) for sign in (1, -1)]
    if instrument != "real_axes":
        raise ValueError("unknown comparison instrument")
    directions = law.port_vectors()[0]
    # Choose one representative of each antipodal port axis.
    axes = [n / np.linalg.norm(n) for n in directions if n[np.flatnonzero(n)[0]] > 0]
    return [rank_one(n, sector=1) for n in axes]


def swap_counts(left, right, rng, shots):
    banks = overlap_records(left, right, rng, shots)["swap_records"]
    return [banks[k]["yes"] for k in ("aa", "bb", "ab")]


def release(start, references, rng, *, erase=False, follow_launch_axes=False):
    states = [law.SECTORS[0] / 3 for _ in range(12)]
    source = int(rng.integers(12))
    frame = np.eye(6)
    if not follow_launch_axes:
        frame[3:, 3:] = Rotation.random(random_state=rng).as_matrix()
    states[source] = frame @ start @ frame.T
    bookings, readings = [], []
    for n in range(WAITS[-1] + 1):
        if n in WAITS:
            # Fresh copies reproduce the published service history at each appointment.
            word = "".join(str(int(rng.random() < law.probability(rho, law.SECTORS[1]))) for rho in states)
            probes = []
            if word.count("1") == 1:
                target = states[word.index("1")]
                probes = [swap_counts(target, ref, rng, PROBE_SHOTS) for ref in references]
            readings.append({"completed_bookings": n, "sector_word": word, "probe_plus_aa_bb_ab": probes})
        if n == WAITS[-1]:
            break
        edge_index = int(rng.integers(len(EDGES)))
        a, b = EDGES[edge_index]
        aa, bb, ab = swap_counts(states[a], states[b], rng, BOOKING_SHOTS)
        bookings.append([edge_index, aa, bb, ab])
        phi = np.clip(2 * (aa + bb - 2 * ab) / BOOKING_SHOTS, 0, 2)
        gates = law.seam_kraus((a, b), np.sqrt(phi))
        if follow_launch_axes and readings[0]["sector_word"].index("1") in (a, b):
            # Identically booked copies of the two supplied, signed launch references.
            references = [law.channel(gates, ref) for ref in references]
        for port in (a, b):
            states[port] = law.channel(gates, states[port])
            if erase:
                states[port] = sum(law.probability(states[port], p) * p / 3 for p in law.SECTORS)
    return {"bookings_edge_aa_bb_ab": bookings, "readings": readings}


def sign_interval(plus, n, comparisons, lower):
    estimate = 2 * plus / n - 1
    radius = np.sqrt(2 * np.log(2 * comparisons / .01) / n)
    return np.clip([estimate - radius, estimate + radius], lower, 1.)


def squared_interval(low, high):
    minimum = 0. if low <= 0 <= high else min(low**2, high**2)
    return np.array([minimum, max(low**2, high**2)])


def bounds(low, high):
    return [float(np.floor(np.clip(low, 0, 1) * 1e7) / 1e7),
            float(np.ceil(np.clip(high, 0, 1) * 1e7) / 1e7)]


def decode_reading(reading, instrument, shots, comparisons):
    """Read only the sector word and the counts. One interval covers each quantity."""
    word = reading["sector_word"]
    result = {"sector_word": word}
    if word.count("1") != 1:
        return result
    banks = reading["probe_plus_aa_bb_ab"]
    if len(banks) != 6:
        raise ValueError("a marked port needs six reference comparisons")
    t = sign_interval(sum(row[0] for row in banks), 6 * shots, comparisons, 1 / 3)
    h = [sign_interval(row[2], shots, comparisons, 0.) for row in banks]
    if instrument == "circular":
        squares = [squared_interval(plus[0] - minus[1], plus[1] - minus[0])
                   for plus, minus in zip(h[::2], h[1::2], strict=True)]
        j = t - np.sum(squares, axis=0)[::-1]
    elif instrument == "real_axes":
        j = 15 * np.mean(np.square(h), axis=0) - 1 - t[::-1]
    else:
        raise ValueError("unknown comparison instrument")
    return {**result, "purity": bounds(*t), "polarization": bounds(*j)}


def join_readings(readings):
    words = {r["sector_word"] for r in readings}
    if len(words) != 1:
        return {"track": "sector word changed"}
    word = words.pop()
    if "1" not in word:
        return {"track": "empty"}
    if word.count("1") != 1:
        return {"track": "multiple marked ports"}
    result = {"track": "one retained address"}
    for quantity in ("purity", "polarization"):
        result[quantity] = [min(r[quantity][0] for r in readings), max(r[quantity][1] for r in readings)]
    return result


def compare(left, right):
    if left["track"] != right["track"]:
        return "resolved difference"
    if left["track"] == "empty":
        return "agree within resolution"
    if left["track"] != "one retained address":
        return "undecided"
    spans = []
    for key in ("purity", "polarization"):
        a, b = left[key], right[key]
        if max(a[0] - b[1], b[0] - a[1]) > RESOLUTION:
            return "resolved difference"
        spans.append(max(a[1] - b[0], b[1] - a[0]))
    return "agree within resolution" if max(spans) <= RESOLUTION else "undecided"


def classify(entries):
    neighbours = {k: {k} for k in entries}
    undecided = []
    for a, b in combinations(entries, 2):
        verdict = compare(entries[a], entries[b])
        if verdict == "agree within resolution":
            neighbours[a].add(b)
            neighbours[b].add(a)
        if verdict == "undecided":
            undecided.append([a, b])
    # Finite resolution can give overlapping groups. Never close them by transitivity.
    groups = {tuple(sorted(group)) for group in neighbours.values()}
    partition = not undecided and all(neighbours[v] == group for group in neighbours.values() for v in group)
    return {"groups": sorted(map(list, groups)) if partition else None, "undecided_pairs": undecided}


def paired_signs(rng):
    previous = json.loads(PAIR_RECORD.read_text())["two_copy_release"]
    at_37 = next(p for p in previous["panels"] if p["local_bookings"] == 37)
    result = {}
    for label, row in (("shared entangled source", at_37["same_bookings"]),
                       ("classically correlated source", previous["classically_correlated_same_bookings"]),
                       ("independent source", previous["independent_same_bookings"])):
        pp, pm, mp, mm = row["counts"]
        n = pp + pm + mp + mm
        a, b = pp + pm, pp + mp
        # Exact contingency-table draw for uniformly permuting the second archive's event IDs.
        matched = int(rng.hypergeometric(b, n - b, a))
        shuffled = [matched, a - matched, b - matched, n - a - b + matched]
        result[label] = {"joined_counts": row["counts"], "shuffled_counts": shuffled,
                         "joined_witness": 2 * (mm - pm) / n,
                         "shuffled_witness": 2 * (shuffled[3] - shuffled[1]) / n}
    return result


def signed_readings(sources, rng, comparisons):
    references = reference_stocks("circular")[-2:]  # independently prepared +/- about the named z axis
    results = {}
    for name in ("circular plus", "circular minus"):
        observers = []
        for _ in range(2):
            record = release(sources[name], references, rng, follow_launch_axes=True)
            intervals = []
            for panel in record["readings"]:
                positive, negative = [sign_interval(row[2], PROBE_SHOTS, comparisons, 0.)
                                      for row in panel["probe_plus_aa_bb_ab"]]
                difference = positive - negative[::-1]
                intervals.append([float(np.floor(difference[0] * 1e7) / 1e7),
                                  float(np.ceil(difference[1] * 1e7) / 1e7)])
            observers.append({"signed_intervals": intervals, "records": record})
        results[name] = observers
    return results


def read_archives(records, controls, shots, comparisons):
    """Decode the two observers' classical archives before opening the source key."""
    lots = records[PROBES[0]].keys()
    reports, tables = {}, {}
    for instrument in PROBES:
        if records[instrument].keys() != lots:
            raise ValueError("the observers recorded different lot identifiers")
        reports[instrument] = {}
        for lot, data in {**records[instrument], "erasure_control": controls[instrument]}.items():
            panels = [decode_reading(r, instrument, shots, comparisons) for r in data["readings"]]
            history = join_readings(panels)
            single = [join_readings([p]) for p in panels]
            changes = {compare(a, b) for a, b in combinations(single, 2)}
            if history["track"] == "sector word changed" or "resolved difference" in changes:
                stability = "resolved difference"
            else:
                stability = "undecided" if "undecided" in changes else "agree within resolution"
            reports[instrument][lot] = {"appointments": panels, "history": history, "over_time": stability}
        tables[instrument] = classify({lot: reports[instrument][lot]["history"] for lot in lots})
    agreement = {lot: compare(*(reports[inst][lot]["history"] for inst in PROBES)) for lot in lots}
    return {"independent_classifications": tables, "cross_observer_verdicts": agreement, "decoded_intervals": reports}


def run():
    rng = np.random.default_rng(SEED)
    sources, commitments = preparations(rng)
    key = {f"L{i:02d}": str(name) for i, name in enumerate(rng.permutation(list(sources)), start=1)}
    records, controls = {}, {}
    # Seven estimates per panel and two more per signed-reference appointment.
    comparisons = (len(key) + 1) * len(PROBES) * len(WAITS) * 7 + 2 * 2 * len(WAITS) * 2
    for instrument in PROBES:
        references = reference_stocks(instrument)
        records[instrument] = {lot: release(sources[name], references, rng) for lot, name in key.items()}
        controls[instrument] = release(sources["circular plus"], references, rng, erase=True)
    return {"law": law.NAME, "seed": SEED, "shots_per_booking_bank": BOOKING_SHOTS,
            "shots_per_reference_bank": PROBE_SHOTS, "ordered_seams": EDGES,
            "simultaneous_coverage": .99, "number_of_estimates_bounded_above_by": comparisons,
            "resolution": RESOLUTION, **read_archives(records, controls, PROBE_SHOTS, comparisons),
            "preparations_after_decoding": key, "axis_filter_first_read_counts": commitments,
            "pair_sign_archives": paired_signs(rng), "aligned_handed_readings": signed_readings(sources, rng, comparisons),
            "observer_records": records, "internal_erasure_control": controls}


def catalogue_entries(result):
    readings = read_archives(result["observer_records"], result["internal_erasure_control"],
                             result["shots_per_reference_bank"], result["number_of_estimates_bounded_above_by"])
    tables = readings["independent_classifications"]
    groups = tables["circular"]["groups"]
    logs = readings["decoded_intervals"]
    agreement = readings["cross_observer_verdicts"]
    if (groups is None or groups != tables["real_axes"]["groups"] or
            any(v != "agree within resolution" for v in agreement.values()) or
            any(logs[lab][lot]["over_time"] != "agree within resolution" for lab in PROBES for lot in agreement)):
        return {"verdict": "no common partition at this resolution", "independent_classifications": tables}
    entries = []
    for group in groups:
        rows = [logs[lab][lot]["history"] for lab in PROBES for lot in group]
        entry = {"anonymous_lots": group, "track": rows[0]["track"],
                 "preparations_on_unblinding": [result["preparations_after_decoding"][lot] for lot in group]}
        for field in ("purity", "polarization"):
            if field in rows[0]:
                entry[field] = [min(row[field][0] for row in rows), max(row[field][1] for row in rows)]
        entries.append(entry)
    return {"resolution": result["resolution"], "groups_in_these_supplied_lots": entries}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--write", action="store_true")
    modes.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.check or args.write:
        data = json.dumps(result, indent=1, allow_nan=False) + "\n"
        if args.write:
            RECEIPT.write_text(data)
        elif RECEIPT.read_text() != data:
            raise SystemExit("observer histories differ from the replay")
        else:
            print("Both observers' records and independent classifications reproduce.")
    else:
        print(json.dumps(catalogue_entries(result), indent=2))


if __name__ == "__main__":
    main()
