"""Run a non-feedback, clocked detector on each complete Level 1 receiver history."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.executable_model.carrier import CELL_SEAMS
from ...clocks.audit import GAP, UNIT, pulse_probabilities
from ...engine import native_inputs, simulate


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "runs"
SOURCE = 25
SHOTS = 131072
RANDOM_SEED = 2026120217


def require(condition, message):
    if not condition:
        raise ValueError(message)


def born_projection(max_pulses):
    """Evolve the published 12-port hand and read port zero in the two quadratures."""
    laplacian = 5 * np.eye(12)
    for first, second in CELL_SEAMS:
        laplacian[first, second] = laplacian[second, first] = -1
    levels, frame = np.linalg.eigh(laplacian / 2)
    subspace = frame[:, np.isclose(levels, GAP)]
    bright = 2 * (subspace @ subspace[0])
    uniform = np.full(12, 1/np.sqrt(12))
    prepared = np.stack([uniform + bright, uniform + 1j*bright], axis=1) / np.sqrt(2)
    unitary = (frame * np.exp(-1j*UNIT*levels)) @ frame.T
    projected = []
    for step in range(max_pulses+1):
        projected.append(np.abs(prepared[0])**2)
        prepared = unitary @ prepared
    result = np.array(projected)
    require(np.allclose(result, pulse_probabilities(np.arange(max_pulses+1), GAP), atol=1e-12),
            "Independent spatial-hand projection does not match the calibration")
    return result


def scheduled_words(graph, reverse, rows):
    ports, loads = native_inputs(graph, reverse, rows)
    words = np.full((len(rows), len(rows)), 65535, dtype="<u2")
    def receive(owner, distances, slots):
        reached = distances < len(rows)
        words[owner, reached] = 16*distances[reached] + 4*np.array(loads)[reached] + slots[reached]
    simulate(ports, loads, schedule="descending", on_owner=receive)
    return words


def load_records():
    reg = next(r for r in json.loads((RUNS/"manifest.json").read_text())["runs"] if r["level"] == 1)
    original = RUNS/reg["archive"]
    require(sha256(original.read_bytes()).hexdigest() == reg["archive_sha256"], "Unverified Level 1 archive")
    with np.load(original, allow_pickle=False) as archive:
        graph, reverse = archive["neighbors"], archive["reverse"]
        baseline = archive["first_receipts"]
    charge = HERE.parent / "charge"
    provenance = json.loads((charge / "results.json").read_text())["level1_witness_array_sha256"]
    with np.load(charge/"level1-switched-rows.npz", allow_pickle=False) as witness:
        for name, expected in provenance.items():
            require(sha256(witness[name].tobytes()).hexdigest() == expected, f"Different witness {name}")
        off, on = witness["neutral"], witness["charged"]
        swapped = witness["sharp_swap_receipts"]
        sharp_rows = witness["sharp_swap_rows"]
    for rows in (off, on):
        require(np.array_equal(scheduled_words(graph, reverse, rows), baseline), "Charge arm changed history")
    changed = np.flatnonzero((swapped != baseline).any(axis=0))
    route = int(on[SOURCE,23])
    receiver = int(graph[SOURCE, route])
    back = int(reverse[SOURCE, route])
    partner = int(graph[SOURCE, on[SOURCE,3]])
    require(changed.tolist() == sorted([SOURCE, partner]), "Wrong sharp-mark origins")
    require(np.all((swapped>>4) == (baseline>>4)), "Sharp preparation changed the receiver order")
    require(np.all(((swapped[:,SOURCE] >> 2) & 3) == 0), "Swapped recipients lack the vacancy marker")
    words = [int(row[receiver, 37+back]) for row in (off,on)]
    for rows, word in zip((off,on), words, strict=True):
        require((rows[SOURCE,34]&3) == 2 and word == 16+2*(rows[SOURCE,35]&1)+(rows[SOURCE,36]&1),
                "Corrected Z reading does not match its actual reciprocal copy")
    require([w & 1 for w in words] == [1,0], "Calibrated charged and neutral preparations did not separate")
    require(np.array_equal(np.flatnonzero(np.any(off != on, axis=1)), [SOURCE, receiver]),
            "Unaccounted change at a receiving station")
    require(np.array_equal(scheduled_words(graph, reverse, sharp_rows), swapped),
            "The swapped comparison archive does not supply the claimed control journals")
    blind = source_blind_records(graph, reverse, partner, off, on, sharp_rows, baseline, swapped)
    return baseline, receiver, words, reg["archive_sha256"], provenance, blind


def source_blind_records(graph, reverse, partner, off, on, sharp, baseline, swapped):
    """Test fresh jointly recorded contacts and late reports with both source addresses masked."""
    excluded = {SOURCE, partner}
    keep = np.array([i not in excluded for i in range(len(graph))])
    words = baseline[:, keep]
    late = {
        "nonseed_origin_receipts":int(np.count_nonzero(words != 65535)),
        "receiver_versions_with_new_nonseed_origins":sum(len(set(row[row != 65535] >> 4)) for row in words),
        "changed_nonseed_origin_receipts_in_sharp_swap":int(np.count_nonzero(words != swapped[:, keep])),
    }
    by_shell = {}
    witnesses = []
    count = changed_charge = changed_sharp = 0
    for i in range(len(graph)):
        if i in excluded:
            continue
        depth = off[i,8:14].copy().view("<u2")
        ordered = np.flatnonzero(depth)
        ordered = ordered[np.argsort(depth[ordered])]
        radius = min(int(baseline[i,origin] >> 4) for origin in excluded)
        group = by_shell.setdefault(str(radius), {"mutual_contacts":0,"charge_arm_changes":0,"sharp_arm_changes":0})
        for rank, port in enumerate(ordered, 1):
            peer = int(graph[i,port])
            if peer in excluded:
                continue
            back = int(reverse[i,port])
            pair = []
            for rows in (off,on,sharp):
                code = int(rows[i,4+port])
                home, other, decision = code&3, (code>>2)&3, code>>4
                require(graph[peer,back] == i and rows[peer,4+back] == (16*decision+4*home+other),
                        "Primary observers do not agree on fresh meter input")
                pair.append([home,other,decision])
            count += 1
            changed_charge += int(pair[0] != pair[1])
            changed_sharp += int(pair[0] != pair[2])
            group["mutual_contacts"] += 1
            group["charge_arm_changes"] += int(pair[0] != pair[1])
            group["sharp_arm_changes"] += int(pair[0] != pair[2])
            if pair[0] != pair[2]:
                witnesses.append({"observer":i,"peer":peer,"accepted_local_contact":rank,
                                  "enrolled_hops_to_nearest_seed":radius,
                                  "original_home_peer_decision":pair[0],"sharp_swap_home_peer_decision":pair[2]})
    return {"excluded_origins_or_contact_endpoints":sorted(excluded),
            "fresh_mutual_contact_perspectives":count, "changed_contacts_in_charge_switch":changed_charge,
            "changed_contacts_in_sharp_swap":changed_sharp,"changed_sharp_swap_witnesses":witnesses,
            "by_enrolled_hops_to_nearest_seed":by_shell,"late_journal":late}


def run():
    baseline, dest, received, archive_hash, pins, blind = load_records()
    arrival = baseline[:,SOURCE] >> 4
    require(np.all(arrival < len(baseline)), "Incomplete enrollment of the test source")
    seal = np.max(np.where(baseline == 65535, 0, baseline >> 4), axis=1) + 1
    require(np.all(((baseline[:,SOURCE] >> 2) & 3) == 2), "Registered source lacks the double marker")
    p = born_projection(2*int(seal.max()) + 1)
    rng = np.random.default_rng(RANDOM_SEED)
    protocols = ["direct_charge_once", "direct_charge_retained", "sharp_mark_once", "sharp_mark_retained"]
    # Each tap has two quadratures of a bare clock plus two quadratures for each detector in each arm.
    total_taps = int((seal+1).sum())
    bound = float(np.sqrt(np.log(2*total_taps*(2+4*len(protocols))/.01)/(2*SHOTS)))
    shell = {}
    examples = {}
    readbacks = {k: [] for k in protocols}
    max_error = max_before = 0.0
    clock_angles, decided = [], {k:[] for k in protocols}
    for owner in range(len(baseline)):
        d = int(arrival[owner])
        versions = np.arange(int(seal[owner])+1, dtype=int)
        samples = rng.binomial(SHOTS, p[versions])
        inferred = np.unwrap(np.arctan2(samples[:,1]/SHOTS-1/6, samples[:,0]/SHOTS-1/6))
        elapsed_at_tag = float((inferred[d] - inferred[0])/(GAP*UNIT))
        clock_angles.append(abs(elapsed_at_tag - d))
        max_error = max(max_error, float(np.max(np.abs(samples/SHOTS - p[versions]))))
        cohort = shell.setdefault(d, {"receivers":0, "seen_direct_weak_facts":0,
                                      "positive_clocked_direct_read":0, "positive_clocked_sharp_read":0})
        cohort["receivers"] += 1
        cohort["seen_direct_weak_facts"] += int(owner == dest)
        example = {}
        for name in protocols:
            is_direct = name.startswith("direct")
            onset = (0 if owner == dest else None) if is_direct else d
            extra = np.zeros_like(versions)
            if onset is not None:
                extra[onset:] = np.arange(len(versions)-onset)+1 if name.endswith("retained") else 1
            off = rng.binomial(SHOTS, p[versions])
            on = rng.binomial(SHOTS, p[versions + extra])
            max_error = max(max_error, float(np.max(abs(off/SHOTS-p[versions]))),
                            float(np.max(abs(on/SHOTS-p[versions+extra]))))
            contrast = np.max(abs(on-off)/SHOTS, axis=1)
            detected = np.flatnonzero(contrast > 2*bound)
            first = int(detected[0]) if len(detected) else None
            require(first == onset, "Clocked change did not first resolve on its registered local tap")
            decided[name].append(first)
            before = contrast if onset is None else contrast[:onset]
            if len(before):
                max_before = max(max_before, float(before.max()))
            if name == "direct_charge_once":
                cohort["positive_clocked_direct_read"] += int(first is not None)
            if name == "sharp_mark_once":
                cohort["positive_clocked_sharp_read"] += int(first is not None)
            if onset is not None:
                readbacks[name].append(float(contrast[onset]))
            if owner in (dest, 72):
                rows = []
                keep = {0,1,2,d,max(0,d-1),min(d+1,int(seal[owner])),int(seal[owner])}
                for v in sorted(keep):
                    rows.append({"tap":v, "conditional_sensor_pulses":int(extra[v]),
                                 "reference_hand_clicks":samples[v].tolist(),
                                 "neutral_or_unmarked_sensor_clicks":off[v].tolist(),
                                 "charged_or_marked_sensor_clicks":on[v].tolist()})
                example[name] = {"first_resolved_local_tap":first,"records":rows}
        if example:
            examples[str(owner)] = {"origin_tag_distance":d,"seal":int(seal[owner]),
                                    "elapsed_reference_pulses_inferred_at_tag":round(elapsed_at_tag,6),
                                    "protocols":example}
    require(max_error < bound, "Shot results fail their simultaneous readout check")
    output = {
        "level":1, "source":SOURCE, "destination":dest, "neutral_then_charged_copied_words":received,
        "owners":len(seal), "source_to_recipient_hops":[int(arrival.min()),int(arrival.max())],
        "semantic_taps_including_version_zero_and_seal":total_taps, "shots_per_axis_per_arm_per_tap":SHOTS,
        "shot_seed": RANDOM_SEED, "source_archive_sha256":archive_hash, "switched_inputs_array_sha256":pins,
        "simultaneous_99_readout_halfwidth":round(bound,6),
        "maximum_observed_probability_error":round(max_error,6),
        "maximum_preshift_two_arm_difference":round(max_before,6),
        "maximum_error_in_inferred_elapsed_clock_pulses_at_tag":round(max(clock_angles),6),
        "gap_per_programmed_pulse_radians":round(GAP*UNIT,9),
        "resolved_first_response_counts":{k:sum(x is not None for x in v) for k,v in decided.items()},
        "smallest_resolved_first_response_quadrature_contrast":{k:round(min(v),6) for k,v in readbacks.items()},
        "shells":{str(d):a for d,a in sorted(shell.items())}, "named_receivers":examples,
        "source_blind_comparisons":blind,
    }
    return output


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = run()
    if args.verify:
        require(result == json.loads((HERE/"results.json").read_text()), "Clock audit differs")
    else:
        print(json.dumps(result, indent=2))
