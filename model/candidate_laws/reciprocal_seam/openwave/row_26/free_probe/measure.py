"""Verify the paired native records and read the fate of a sharp test preparation."""

import argparse
from hashlib import sha256
import json

import numpy as np

from model.candidate_laws.reciprocal_seam_history.source import archived_run_bytes

from ...receipts import matches
from .experiment import BALANCED_PANELS, BASE, OBSERVATIONS, PANELS, SUMMARY, counter_sites, references, require


def schedule(graph, reverse, reference):
    ballots = reference[:, 14:22].copy().view("<u8").ravel()
    require(len(set(ballots)) == len(graph), "Equal ballots on the release sphere")
    edges = []
    for a, adjacent in enumerate(graph):
        for i, peer in enumerate(adjacent):
            b, j = int(peer), int(reverse[a, i])
            require(graph[b, j] == a and reverse[b, j] == i, "Open reciprocal gateway")
            if ballots[a] > ballots[b]:
                enrolled = bool(reference[a, 7] & (1 << i) and reference[b, 7] & (1 << j))
                edges.append((a, i, b, j, enrolled))
    return sorted(edges, key=lambda e: (ballots[e[0]], ballots[e[2]]), reverse=True)


def replay(initial, edges, local=None, panels=None, sharp_digest=None):
    """Run the sharp primary service. Reconstruct the native local words when supplied."""
    stocks = initial.copy()
    partners = np.full(initial.shape, -1, dtype=np.int16)
    record_words = panels is not None or sharp_digest is not None
    if record_words:
        words = np.empty((*initial.shape, 3), dtype=np.uint8)
    if sharp_digest is not None:
        ports = np.full(initial.shape, 255, dtype=np.uint8)
    for a, i, b, j, enrolled in edges:
        x, y = stocks[:, a], stocks[:, b]
        strict = ((x == 0) & (y == 2) | (x == 2) & (y == 0)) & enrolled
        if record_words:
            status = strict.astype(np.uint8) if enrolled else 3
            words[:, a, i] = x | (y << 2) | (status << 4)
            words[:, b, j] = y | (x << 2) | (status << 4)
        stocks[strict, a] = stocks[strict, b] = 1
        partners[strict, a], partners[strict, b] = b, a
        if sharp_digest is not None:
            ports[strict, a], ports[strict, b] = i, j
    if panels is not None:
        k = np.arange(len(stocks))[:, None]
        require(np.array_equal(panels[:, :, 4:7], words[k, local]), "Native local offer differs")
        require(np.array_equal(panels[:, :, 1], stocks[k, local]), "Native settled stock differs")
    if sharp_digest is not None:
        sealed = np.empty((*initial.shape, 7), dtype=np.uint8)
        sealed[:, :, 0], sealed[:, :, 1] = initial, stocks
        sealed[:, :, 2] = np.where(partners >= 0, 2, initial == 1)
        sealed[:, :, 3], sealed[:, :, 4:7] = ports, words
        require(sha256(sealed.data).hexdigest() == sharp_digest, "Whole-sphere primary fields differ")
    return partners


def counts(values):
    keys, number = np.unique(values, return_counts=True)
    return {str(k): int(n) for k, n in zip(keys, number)}


def difference_paths(partners, initial, edges, source, counter):
    """Test chronological source reachability on every differing accepted service."""
    low, high = partners[:, 0], partners[:, 1]
    reachable = np.zeros_like(low, dtype=bool)
    reachable[np.arange(len(source)), :, source] = True
    if counter is not None:
        reachable[np.arange(len(source)), :, counter] = True
    size = np.zeros(low.shape[:2], dtype=np.int16)
    degree = np.zeros_like(low, dtype=np.uint8)
    for a, _, b, _, _ in edges:
        changed = (low[:, :, a] == b) != (high[:, :, a] == b)
        require(np.all(~changed | reachable[:, :, a] | reachable[:, :, b]),
                "A differing accepted edge has no earlier route to the external source")
        reachable[:, :, a] |= changed
        reachable[:, :, b] |= changed
        degree[:, :, a] += changed
        degree[:, :, b] += changed
        size += changed
    require(np.max(degree) <= 2, "Branching strict-edge difference")
    if counter is None:
        require(np.all(np.sum(degree == 1, axis=2) == 2 * (size > 0)), "Single-source difference is cyclic")
        # A nonempty path moves the two incremental units to its two ends.
        # Without a changed edge both units stay at the source.
        expected = (degree == 1).astype(int)
        expected[np.arange(len(source)), :, source] += 2 * (size == 0)
        settled = np.where(partners >= 0, 1, initial).astype(int)
        require(np.array_equal(settled[:, 1] - settled[:, 0], expected), "Incorrect signed endpoint increments")
    return counts(size)


def probe_counts(lo, hi, probe, source, radius, metric, neighbors):
    different = lo != hi
    rerouted = (lo >= 0) & (hi >= 0) & different
    outward = metric[source, np.where(hi >= 0, hi, probe)] - metric[source, np.where(lo >= 0, lo, probe)]
    return {
        "both_silent": int(np.sum((lo < 0) & (hi < 0))),
        "same_strict_partner": int(np.sum((lo >= 0) & ~different)),
        "strict_only_with_source_0": int(np.sum((lo >= 0) & (hi < 0))),
        "strict_only_with_source_2": int(np.sum((lo < 0) & (hi >= 0))),
        "different_strict_partners": int(rerouted.sum()),
        "different_fates_by_initial_separation": counts(radius[different]),
        "pairs_by_initial_separation": counts(radius),
        "different_fates_without_a_shared_gateway": int(np.sum(different & ~np.any(neighbors[probe] == source[:, None], axis=1))),
        "source_2_minus_source_0_partner_distance_on_different_fates": counts(outward[different]),
        "source_is_strict_partner_in_either_arm": int(np.sum((lo == source) | (hi == source))),
    }


def terminal(body_records, panels, body, reverse):
    """Read appointment outcomes, corroborating each booked source end at its receivers."""
    granted = body_records[:, 22] == 1
    require(np.all(body_records[~granted, 33] == 255) and np.all(body_records[~granted, 40:44] == 255),
            "Unbooked terminal clock has readings")
    k = np.flatnonzero(granted)
    r = body_records[k]
    port = r[:, 23]
    incoming = panels[k, 1 + port, 37 + reverse[body[k], port]]
    formed = r[:, 2] == 2
    expected = np.where(formed, 16 | ((r[:, 35] & 1) << 1) | (r[:, 36] & 1),
                        8 | (r[:, 31] << 1) | r[:, 32])
    require(np.array_equal(incoming, expected), "Uncorroborated terminal delivery")
    f = r[formed]
    held = panels[k[formed], 1 + f[:, 3]]
    require(np.array_equal(held[:, 45], f[:, 34] // 4)
            and np.array_equal(held[:, 46], (f[:, 35] >> 1) | ((f[:, 36] >> 1) << 1)),
            "Uncorroborated held readout")
    paired = body_records.reshape(-1, 2, 3, 48)
    result = {}
    for load in range(3):
        low, high = paired[:, 0, load], paired[:, 1, load]
        both = (low[:, 22] == 1) & (high[:, 22] == 1)
        require(np.array_equal(low[both, 23:31], high[both, 23:31]), "Original clock settings differ")
        equal = (low[:, 33] == high[:, 33]) & np.all(low[:, 40:44] == high[:, 40:44], axis=1)
        result[str(load)] = {
            "terminal_status_source_0": counts(low[:, 22]), "terminal_status_source_2": counts(high[:, 22]),
            "booked_in_both": int(both.sum()), "matched_exposure_or_hand_changes": int(np.sum(both & ~equal)),
            "booked_in_one_arm_only": int(np.sum((low[:, 22] == 1) != (high[:, 22] == 1))),
        }
    return result


def measure(balanced=False):
    base = references()
    graph, before, reverse = base["neighbors"], base["primary_rows"], base["reverse"]
    n = len(graph)
    with np.load(BALANCED_PANELS if balanced else PANELS, allow_pickle=False) as archive:
        raw, full_hash = archive["rows"], str(archive["full_sphere_sha256"])
        sharp_digest = str(archive["full_sharp_sha256"])
    require(raw.shape == (n, n - 1 - int(balanced), 2, 3, 4, 48) and raw.dtype == np.uint8, "Unexpected panel layout")
    panels = raw.reshape(-1, 4, 48)
    body_records = panels[:, 0]
    eligible = ~np.eye(n, dtype=bool)
    if balanced:
        eligible[np.arange(n), counter_sites(base)] = False
    s, p = np.where(eligible)
    counter = counter_sites(base)[s] if balanced else None
    source, body = np.repeat(s, 6), np.repeat(p, 6)
    k = np.arange(len(body))
    stations = np.column_stack((body, graph[body]))
    initial = np.broadcast_to(before[:, 0], (len(body), n)).copy()
    initial[k, source] = np.tile([0, 0, 0, 2, 2, 2], len(s))
    initial[k, body] = np.tile([0, 1, 2], 2 * len(s))
    if balanced:
        initial[k, np.repeat(counter, 6)] = 2 - initial[k, source]
        totals = initial.sum(axis=1).reshape(-1, 2, 3)
        require(np.array_equal(totals[:, 0], totals[:, 1]), "Unequal inventory in redistribution arms")
    require(np.array_equal(panels[:, :, 0], initial[k[:, None], stations])
            and np.array_equal(panels[:, :, 7:22], before[stations, 7:22])
            and np.all(panels[:, :, 47] == 1), "Changed panel stations, ballots, depth or coverage")
    edges = schedule(graph, reverse, before)
    partners = replay(initial, edges, stations, panels, sharp_digest)
    local_partner = partners[k[:, None], stations]
    formed = local_partner >= 0
    require(np.array_equal(panels[:, :, 2], np.where(formed, 2, (panels[:, :, 0] == 1).astype(int)))
            and np.all(panels[:, :, 3][~formed] == 255)
            and np.all(panels[:, :, 3][formed] < 3)
            and np.array_equal(graph[stations[formed], panels[:, :, 3][formed]], local_partner[formed]),
            "Wrong partner or formation class")
    # Read actual partners from each body's delivered slot; -1 retains an unserved body.
    dest = np.where(body_records[:, 2] == 2, graph[body, np.minimum(body_records[:, 3], 2)].astype(int), -1)
    paired = dest.reshape(-1, 2, 3)
    if not balanced:
        require(np.all((paired[:, 0, 0] < 0) | (paired[:, 1, 0] >= 0))
                and np.all((paired[:, 1, 2] < 0) | (paired[:, 0, 2] >= 0)),
                "The source increase reversed the ordered response of an extreme body")
    metric = (base["first_receipts"] >> 4).astype(int)
    # The published journal crosses mutually enrolled gateways. Closed physical
    # neighbors can therefore have a separation larger than one in this journal.
    shortest = np.full((n, n), n, dtype=int)
    np.fill_diagonal(shortest, 0)
    for a, _, b, _, enrolled in edges:
        if enrolled:
            shortest[a, b] = shortest[b, a] = 1
    for via in range(n):
        shortest = np.minimum(shortest, shortest[:, via, None] + shortest[None, via, :])
    require(np.array_equal(metric, shortest), "Journal separation differs from the enrolled graph")
    radius = metric[s, p]
    result = {str(load): probe_counts(paired[:, 0, load], paired[:, 1, load], p, s, radius, metric, graph)
              for load in range(3)}
    if balanced:
        counter_radius = metric[counter, p]
        for load in range(3):
            low, high = paired[:, 0, load], paired[:, 1, load]
            different = low != high
            remote = (radius > 1) & (counter_radius > 1)
            high_end = np.where(high >= 0, high, p)
            low_end = np.where(low >= 0, low, p)
            source_change = metric[s, high_end] - metric[s, low_end]
            counter_change = metric[counter, high_end] - metric[counter, low_end]
            result[str(load)].update({
                "pairs_beyond_one_enrolled_hop_from_both_ends": int(remote.sum()),
                "different_fates_beyond_one_enrolled_hop_from_both_ends": int(np.sum(different & remote)),
                "different_fates_by_nearest_prepared_end": counts(np.minimum(radius, counter_radius)[different]),
                "distance_changes_to_source_and_counter_on_different_fates": joint_counts(source_change, counter_change, different),
                "distance_changes_to_source_and_counter_on_different_remote_fates": joint_counts(source_change, counter_change, different & remote),
            })
    reverse_fate = replay(initial, reversed(edges))[k, body].reshape(paired.shape)
    control = {}
    for load in range(3):
        different = paired[:, 0, load] != paired[:, 1, load]
        reversed_different = reverse_fate[:, 0, load] != reverse_fate[:, 1, load]
        control[str(load)] = {
            "changed_single_arm_fates": int(np.sum(reverse_fate[:, :, load] != paired[:, :, load])),
            "source_response_native_only": int(np.sum(different & ~reversed_different)),
            "source_response_reversed_only": int(np.sum(reversed_different & ~different)),
        }
    with np.load(OBSERVATIONS, allow_pickle=False) as archive:
        baseline = archive["rows"][int(balanced)]
        body_index = p - (p > s)
        if balanced:
            body_index -= p > counter
        implicit = raw[s, body_index, :, before[p, 0]]
        expected = baseline[s[:, None], np.arange(2)[None, :]]
        neighborhood = np.column_stack((p, graph[p]))
        require(np.array_equal(implicit, expected[np.arange(len(s))[:, None, None],
                               np.arange(2)[None, :, None], neighborhood[:, None, :]]),
                "The unmodified body fails its published exterior control")
        native_hash, table_hash = str(archive["native_kernel_sha256"]), str(archive["probability_table_sha256"])
    return {
        "level": int(base["level"]), "seed": int(base["seed"]), "ordered_source_body_pairs": len(s),
        "complete_native_preparations": len(k), "records_per_panel": 4,
        "source_load_order": [0, 2], "body_load_order": [0, 1, 2],
        "native_kernel_sha256": native_hash, "probability_table_sha256": table_hash,
        "published_archive_sha256": sha256(archived_run_bytes(BASE)).hexdigest(),
        "exterior_control_sha256": sha256(OBSERVATIONS.read_bytes()).hexdigest(),
        "full_native_record_stream_sha256": full_hash,
        "full_native_sharp_record_stream_sha256": sharp_digest,
        "body_panels_array_sha256": sha256(raw.tobytes()).hexdigest(),
        "fates": result, "terminal": terminal(body_records, panels, body, reverse),
        "changed_strict_edge_count_per_source_switch": difference_paths(
            partners.reshape(-1, 2, 3, n), initial.reshape(-1, 2, 3, n), edges, s, counter),
        "derived_reversed_priority_control": control,
    }


def joint_counts(first, second, selected):
    pairs, number = np.unique(np.column_stack((first[selected], second[selected])), axis=0, return_counts=True)
    return [{"source": int(s), "counter": int(c), "pairs": int(n)} for (s, c), n in zip(pairs, number)]


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--deposit", action="store_true", help="write the verified summary")
    mode.add_argument("--verify", action="store_true", help="compare the typed deposit (default)")
    args = cli.parse_args()
    result = measure()
    result["fixed_total_redistribution"] = measure(balanced=True)
    if args.deposit:
        SUMMARY.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    else:
        require(matches(SUMMARY, result), "The deposited measurement differs")
    print(f"Verified {result['complete_native_preparations']} single-source and "
          f"{result['fixed_total_redistribution']['complete_native_preparations']} fixed-total native preparations")
