"""Reconstruct the reversible site and enrolled-bond assay on archived strict services."""

import csv
import gzip

import numpy as np

from ....thermal_probes.work.work_probe import before, instrument, observed, trial


def require(condition, message):
    if not np.all(condition):
        raise ValueError(message)


def ranks(records):
    return records[:, 8:14:2].astype(np.int32) + 256 * records[:, 9:14:2].astype(np.int32)


def formation_work(rows, graph, endpoint_a, slot_a, endpoint_b, slot_b, seam_sign):
    """Return independent pre-service bond-work gains in half-gaps, in input order.

    The input index arrays locate the native ends in the local material board.
    Every strict service takes (2,0) to (1,1), giving two site half-gaps.
    For the bond assignment each incident enrolled (2,0) bond costs one half-gap.
    All these terms vanish when both marked sites become singles. Read each
    exterior site's sharp stock immediately before the marked service's rank.
    """
    arrays = [np.asarray(a) for a in (endpoint_a, slot_a, endpoint_b, slot_b, seam_sign)]
    n = len(arrays[0])
    require(all(a.shape == (n,) for a in arrays), "Incomplete marked seam inputs")
    require(rows.ndim == 2 and rows.shape[1] == 48 and graph.shape == (len(rows), 3),
            "Invalid native material/geometry dimensions")
    half_gaps = np.ones(n, dtype=np.int8)  # Count the shared strict seam exactly once.
    for start in range(0, n, 65536):
        block = slice(start, start+65536)
        a, sa, b, sb, signs = [v[block] for v in arrays]
        require((a >= 0) & (b >= 0) & (a < len(rows)) & (b < len(rows)) & (a != b) &
                (sa >= 0) & (sa < 3) & (sb >= 0) & (sb < 3), "Invalid marked endpoints")
        require((graph[a, sa] == b) & (graph[b, sb] == a), "Wrong marked-seam slots")
        row_index = np.arange(len(a))
        for owner, marked_slot, peer, signed in ((a, sa, b, signs), (b, sb, a, -signs)):
            records = rows[owner]
            strict = records[:, 4:7] >> 4 == 1
            require((records[:, 47] == 1) & (records[:, 1] == 1) &
                    (strict.sum(axis=1) == 1) & strict[row_index, marked_slot],
                    "The marked site must report exactly one formation")
            q = records[:, 0].astype(np.int32)
            require(((q == 0) | (q == 2)) & (q - 1 == signed), "Marked sign or stock differs")
            depths = ranks(records)
            marked_rank = depths[row_index, marked_slot]
            for slot in range(3):
                adjacent = graph[owner, slot]
                require((adjacent >= 0) & (adjacent < len(rows)), "Missing incident material site")
                back = graph[adjacent] == owner[:, None]
                require(back.sum(axis=1) == 1, "Incident neighbor lacks a unique reverse port")
                back_slot = back.argmax(axis=1)
                neighbor_rows = rows[adjacent]
                neighbor_depths = ranks(neighbor_rows)
                code = records[:, 4+slot]
                other_code = neighbor_rows[row_index, 4+back_slot]
                own_snapshot, other_snapshot, outcome = code & 3, (code >> 2) & 3, code >> 4
                voted = ((records[:, 7] >> slot) & 1) & ((neighbor_rows[:, 7] >> back_slot) & 1)
                accepted = voted.astype(bool)
                require((outcome == other_code >> 4) & (own_snapshot == (other_code >> 2) & 3)
                        & (other_snapshot == other_code & 3)
                        & (depths[:, slot] == neighbor_depths[row_index, back_slot])
                        & (accepted == (depths[:, slot] > 0)) & (accepted == (outcome != 3)),
                        "Incident seam receipts disagree")
                require((~strict[:, slot]) | ((own_snapshot == q) & (q+other_snapshot == 2)),
                        "Native strict snapshot differs")
                neighbor_strict = neighbor_rows[:, 4:7] >> 4 == 1
                initial = neighbor_rows[:, 0]
                require((neighbor_rows[:, 47] == 1) & (initial <= 2) &
                        (neighbor_strict.sum(axis=1) <= 1) &
                        (np.where(neighbor_strict.any(axis=1), 1, initial) == neighbor_rows[:, 1]),
                        "Exterior sharp history is incomplete")
                already_repaired = (neighbor_strict & (neighbor_depths < marked_rank[:, None])).any(axis=1)
                outside = np.where(already_repaired, 1, initial)
                half_gaps[block] += accepted & (adjacent != peer) & (outside+q == 2)
    require((half_gaps >= 1) & (half_gaps <= 5), "Bond-work range failed")
    return half_gaps


def crosscheck_meter(rows, graph, endpoint_a, endpoint_b, half_gaps):
    """Compare one example of every observed gain with the original scalar reversible meter."""
    def reader(site):
        return tuple(map(int, graph[site])), rows[site]
    history = observed(reader)
    controls = {}
    for gain in np.unique(half_gaps):
        i = int(np.flatnonzero(half_gaps == gain)[0])
        nodes = sorted((int(endpoint_a[i]), int(endpoint_b[i])), key=lambda node: history(node)[0])
        rank = next(depth for depth, other, _, _, strict in history(nodes[0])[2]
                    if other == nodes[1] and strict)
        fixed = instrument(history, nodes, rank)
        input_loads = tuple(before(history, x, rank) for x in nodes)
        require(input_loads == (0, 2), "Unregistered work orientation")
        observed_half_gaps = {}
        for model in ("site", "bond"):
            reading = trial(input_loads, ["repair"], fixed, model, initial=0)
            observed_half_gaps[model] = reading["weight_half_units"][-1]
        require(observed_half_gaps == {"site": 2, "bond": int(gain)}, "Scalar weight differs")
        controls[str(gain)] = {"seam_row_zero_based": i, "native_rank": rank,
                               "observed_half_gaps": observed_half_gaps}
    return controls


def signed_work_panel(rows, graph, lookup, seams, half_gaps, receipts_path):
    """Join each third receiver's corrected sign to the work on that particular marked seam."""
    with gzip.open(receipts_path, "rt", newline="") as f:
        reader = csv.reader(f)
        columns = next(reader)
        fields = dict(zip(columns, zip(*reader, strict=True), strict=True))
    def number(name):
        return np.asarray(fields[name], dtype=np.int64)

    source_key, partner_key, receiver_key = map(number, ("source_offset", "partner_offset", "receiver_offset"))
    source, partner, receiver = map(lookup, (source_key, partner_key, receiver_key))
    slot, route, receiver_slot = map(number, ("source_seam_slot", "source_route_slot", "receiver_slot"))
    native, held = rows[source], rows[partner]
    # The archived formation uses the lower-address endpoint as active source.
    require((source_key < partner_key) & (partner_key != receiver_key) & (native[:, 2] == 2)
            & (native[:, 3] == slot) & (native[:, 22] == 1) & (native[:, 23] == route)
            & (graph[source, slot] == partner) & (graph[source, route] == receiver)
            & (graph[receiver, receiver_slot] == source), "Unmatched third-receiver route")
    require((native[:, 35] == number("raw_active")+2*number("raw_partner"))
            & (native[:, 36] == number("corrected_active")+2*number("corrected_partner"))
            & (held[:, 46] == number("raw_partner")+2*number("corrected_partner"))
            & (rows[receiver, 37+receiver_slot] == number("incoming_byte"))
            & (number("incoming_byte") == 16+2*number("raw_active")+number("corrected_active")),
            "A linked observer disagrees on the recorded bits")
    labels = np.array(["X", "Y", "Z"])
    require((labels[native[:, 34] % 4] == np.asarray(fields["active_axis"]))
            & (labels[native[:, 34] // 4] == np.asarray(fields["partner_axis"])),
            "The monitored Pauli axes differ")
    dart = 3*seams["first_offset"]+seams["first_slot"]
    order = np.argsort(dart)
    selected = order[np.searchsorted(dart[order], 3*source_key+slot)]
    require((seams["first_offset"][selected] == source_key) & (seams["second_offset"][selected] == partner_key)
            & (seams["first_slot"][selected] == slot) & (seams["component_id"][selected] == number("component_id"))
            & (seams["seam_sign"][selected] == number("seam_sign")) & (len(np.unique(selected)) == len(selected)),
            "Ambiguous mark or repeated delivered stock")
    is_z = np.asarray(fields["active_axis"]) == "Z"
    signs = number("corrected_active")
    readings = {}
    for gain in np.unique(half_gaps):
        observed = signs[is_z & (half_gaps[selected] == gain)]
        readings[str(gain)] = np.bincount(observed, minlength=2).tolist()
    return {"all_linked_third_receipts": len(selected), "active_Z_receipts": int(is_z.sum()),
            "lower_upper_counts_by_repair_gain_half_gaps": readings,
            "site_work_gaps_per_delivered_formation": 1}
