"""Read the paired spin counters from the authenticated v2 reporting shards."""

import hashlib
import io
import json
import struct
import zlib
from pathlib import Path

import numpy as np

from ..coupled_decode import STATUS
from ..gauge.pointed_chart import AmbiguousFrame, choose_frame, inv, mul
from .ballot import seed_from_ballot


BASE = "https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2"
MANIFESTS = {
    "level13": "bf4b660be12f455ac1774f7a977636dbcfdab7c16791db9be11e1398a2606ec0",
    "level202": "90b5418f0ba3b1da046d8363733dd4ebf91371cbf9040b54a0f233976bcd60e4",
}
HEADER = struct.Struct("<8sHHHII")
PACKED = np.dtype([("keys", ">u4", 4), ("mouths", "u1", 6), ("receipt", "u1", 48)])
SHAPE = (120, 157, 3, 3, 2, 4)
HERE = Path(__file__).parent
SNAPSHOTS = {
    "level13": (7255, "4fa1010f6827aa76d028967cf29a28d4edff7a744c20685bbd1296ea1981d9f3"),
    "level202": (12333, "acf12e412c5653d5ea6d48170567026cc2ff6ec4404739b26370a89871d0bdf4"),
}
LEDGER_SHA256 = "01340d924496e76c02ada068e710bcde4e5b63a1017d17023e7cc75d4dfb5ea4"
CHART30 = "f77434c078e4e4aa11d5e82106a3207a23b0224926883de3394b6fb55aebb248"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def measured_chart():
    raw = zlib.decompress((HERE / "chart30.f64.zlib").read_bytes())
    require(hashlib.sha256(raw).hexdigest() == CHART30, "Measured chart differs from the deposited source")
    return np.frombuffer(raw, "<f8").reshape(1, 157, 2, 3, 3)


def published_ledger(region):
    text = (HERE / "counts.json").read_text(encoding="utf-8")
    require(hashlib.sha256(text.encode()).hexdigest() == LEDGER_SHA256, "Spin ledger differs")
    return json.loads(text)[region]


def counts_hash(counts):
    return hashlib.sha256(counts.astype("<i8", copy=False).tobytes()).hexdigest()


def load_counts(region):
    """Reconstruct the full original-partner count table, including every zero chart and setting."""
    data = (HERE / (region + ".npz")).read_bytes()
    require((len(data), hashlib.sha256(data).hexdigest()) == SNAPSHOTS[region], "Spin count file differs")
    ledger = published_ledger(region)
    with np.load(io.BytesIO(data), allow_pickle=False) as compressed:
        require(set(compressed.files) == {"charts", "counts"}, "Unexpected spin count fields")
        charts, recorded = compressed["charts"], compressed["counts"]
    require(charts.dtype == np.uint8 and charts.ndim == 1 and np.all(charts < SHAPE[0]) and
            np.all(charts[1:] > charts[:-1]) and recorded.dtype == "<u4" and
            recorded.shape == (len(charts), *SHAPE[1:]), "Unexpected chart or paired count shape")
    counts = np.zeros(SHAPE, dtype=np.int64)
    counts[charts] = recorded
    require(counts_hash(counts) == ledger["counts_le_i64_sha256"] and
            np.all(counts.sum(axis=(0, 1, 2, 3, 5)) == ledger["acquired_pairs"]) and
            np.array_equal(counts[..., 0, :].sum(axis=-1), counts[..., 1, :].sum(axis=-1)),
            "Decoded archive counts disagree with the complete original pairs")
    return counts, ledger


def shard_frames(data, entry):
    """Read the fixed-width v2 format and validate the native-key frame index."""
    require(len(data) == entry["bytes"] and hashlib.sha256(data).hexdigest() == entry["sha256"],
            "Spin shard length or digest differs")
    magic, width, record, packed, frame, n = HEADER.unpack_from(data)
    require((magic, width, record, packed, frame, n) ==
            (b"JLAWFRM1", 4, 48, PACKED.itemsize, entry["frame_rows"], entry["count"]) and frame > 0,
            "Unexpected native spin archive layout")
    blocks = (n + frame - 1) // frame
    index = np.frombuffer(data, dtype=[("key", ">u4"), ("offset", "<u4")], count=blocks, offset=HEADER.size)
    end_index = HEADER.size + blocks * 8
    offsets = [*map(int, index["offset"]), struct.unpack_from("<I", data, end_index)[0]]
    require(offsets[0] == end_index + 4 and offsets[-1] == len(data), "Invalid frame extent")
    prior = -1
    for i, (start, end) in enumerate(zip(offsets[:-1], offsets[1:], strict=True)):
        require(start < end, "Empty or inverted spin frame")
        count = min(frame, n - i * frame)
        decoder = zlib.decompressobj()
        raw = decoder.decompress(data[start:end], count * packed + 1)
        require(len(raw) == count * packed and decoder.eof and not decoder.unused_data,
                "Incomplete or trailing native frame data")
        block = np.frombuffer(raw, PACKED)
        keys = block["keys"][:, 0]
        require(keys[0] == index[i]["key"] and int(keys[0]) > prior and np.all(keys[1:] > keys[:-1]),
                "Frame native addresses disagree with the index")
        if i == 0:
            require(int(keys[0]) == int(entry["min_key"], 16), "Unexpected first address")
        prior = int(keys[-1])
        yield block
    require(prior == int(entry["max_key"], 16), "Unexpected last address")


def wrong_partner_idle(receipts, source_ids):
    """Cycle the corrected held bits across distinct original pairs at fixed chart and axis."""
    tally = {"pairs": 0, "original_equal": 0, "reassigned_equal": 0, "singleton": 0}
    for chart in np.unique(receipts[:, 24]):
        for axis in range(3):
            use = ((receipts[:, 24] == chart) & (receipts[:, 29] == 0) &
                   (receipts[:, 34] == 5 * axis))
            order = np.flatnonzero(use)
            if len(order) < 2:
                tally["singleton"] += len(order)
                continue
            order = order[np.argsort(source_ids[order])]
            joint = receipts[order, 36]
            active, held = joint & 1, joint >> 1
            tally["pairs"] += len(order)
            tally["original_equal"] += int(np.count_nonzero(active == held))
            tally["reassigned_equal"] += int(np.count_nonzero(active == np.roll(held, -1)))
    return tally


def random_words(seed, ids, stream):
    """Reconstruct the native unsigned 64-bit stream at each supplied address."""
    def mix(x):
        x = (x ^ (x >> 30)) * np.uint64(0xbf58476d1ce4e5b9)
        x = (x ^ (x >> 27)) * np.uint64(0x94d049bb133111eb)
        return x ^ (x >> 31)

    salt = np.uint64(seed) ^ mix(ids.astype(np.uint64) + np.uint64(0x9e3779b97f4a7c15))
    code = np.array([0xd1b54a32d192ed03 + stream], dtype=np.uint64)
    return mix(salt ^ mix(code))


def choices(seed, ids, stream, bound):
    """Reconstruct a bounded draw, including the native rejection and retry."""
    out = np.empty(len(ids), dtype=np.uint64)
    remaining = np.arange(len(ids))
    seeds = np.asarray(seed, dtype=np.uint64)
    while len(remaining):
        words = random_words(seeds[remaining] if seeds.ndim else seeds, ids[remaining], stream)
        keep = words >= (2**64 % bound)
        out[remaining[keep]] = words[keep] % bound
        remaining = remaining[~keep]
        stream += 4096
    return out


def native_equal(chart, trial, arm, active_axis, held_axis, uniform):
    p = (1 + chart[trial, arm, active_axis, held_axis]) / 2
    return uniform < np.clip(p, 0, 1)


def scheduled_active(seed, source, arm):
    """Local sign at the active reader for any actual setting."""
    return choices(seed, source, 54 + 2 * arm, 2)


def scheduled_held(seed, source, chart, arm, held_axis):
    """Recover the scheduled trial and active axis from the local ballot seed and the partner address."""
    trial = choices(seed, source, 32, 157)
    scheduled_axis = choices(seed, source, 52, 3)
    active_coin = scheduled_active(seed, source, arm)
    uniform = (random_words(seed, source, 55 + 2 * arm) >> 11).astype(float) * 2.0**-53
    equal = native_equal(chart, trial, arm, scheduled_axis, held_axis, uniform)
    return np.where(equal, active_coin, 1 - active_coin)


def check_parity(source, r, seed, held_seed, chart):
    require(np.all(r[:, 24] == 30), "Compact parity replay requires the deposited chart 30")
    trials = r[:, 29]
    actual_axis, held_axis = r[:, 34] & 3, r[:, 34] >> 2
    controls = {}
    for arm in (0, 1):
        uniform = (random_words(seed, source, 55 + 2 * arm) >> 11).astype(float) * 2.0**-53
        equal = native_equal(chart, trials, arm, actual_axis, held_axis, uniform)
        recorded = r[:, 35 + arm]
        require(np.array_equal(equal, (recorded & 1) == (recorded >> 1)),
                "Original partner parity disagrees with the source probability and stream")
        # Study the declared deterministic schedule. The held reader receives
        # its own setting and shared booking information in every intervention.
        predicted_active = scheduled_active(seed, source, arm)
        predicted_held = scheduled_held(held_seed, source, chart, arm, held_axis)
        predicted = predicted_active + 2 * predicted_held
        require(np.array_equal(predicted, recorded), "Scheduled local instructions differ from deposited signs")
        reference = predicted_active == predicted_held
        assigned = {}
        mixed = np.zeros(len(source), dtype=bool)
        for shift in (1, 2):
            intervened = native_equal(chart, trials, arm, (actual_axis + shift) % 3, held_axis, uniform)
            different = intervened != reference
            assigned[str(shift)] = int(np.count_nonzero(different))
            mixed |= different
        controls[("outward", "corrected")[arm]] = {
            "scheduled_joint_bytes_exact": len(recorded),
            "held_sign_changes_under_active_axis_shift": assigned,
            "events_with_mixed_native_held_signs": int(np.count_nonzero(mixed)),
        }
    return controls


def reported_indices(owners, target):
    pos = np.searchsorted(owners, target)
    present = (pos < len(owners)) & (owners[np.minimum(pos, len(owners) - 1)] == target)
    return present, pos[present]


def sibling(keys):
    return (keys & ~np.uint32(3)) + np.where((keys & 3) == 3, 0, 3).astype(np.uint32)


def recorded_ballots(rows, indices):
    return np.ascontiguousarray(rows[indices, 14:22]).view("<u8").reshape(-1)


def check_grants(keys, rows, mouths):
    """Replay selection of formed stock from the strict repair, offers and visible sibling ballots."""
    owners = keys[:, 0]
    formed = rows[:, 2] == 2
    slot = rows[:, 3]
    for s in range(3):
        strict = (rows[:, 4 + s] == 18) | (rows[:, 4 + s] == 24)
        require(np.array_equal(strict, formed & (slot == s)), "Strict primary record disagrees with formed stock")
    fi = np.flatnonzero(formed)
    require(np.all(slot[fi] < 3) and np.all(rows[fi, 1] == 1) and np.all(rows[fi, 47] == 1) and
            np.all((rows[fi, 7] >> slot[fi]) & 1) and
            np.array_equal(rows[fi, 0], rows[fi, 4 + slot[fi]] & 3),
            "Invalid strict primary preparation or certificate")
    partner = keys[fi, 1 + slot[fi]]
    passive = owners[fi] > partner
    require(np.all(owners[fi] != partner) and np.array_equal(rows[fi, 22] == 3, passive),
            "Native original pair orientation disagrees with its disposition")
    ids = fi[~passive]
    own = owners[ids]
    route = rows[ids, 23]
    require(np.all(route < 3) and np.array_equal(keys[ids, 1 + route], sibling(own)),
            "Formed stock lacks its native sibling route")
    dp, di = reported_indices(owners, sibling(own))
    reverse = keys[di, 1:] == own[dp, None]
    require(np.all(reverse.sum(axis=1) == 1), "Formed source and sibling lack a reciprocal native route")
    back = reverse.argmax(axis=1)
    offered = ((rows[ids, 7] >> route) & 1).astype(bool)
    offered[dp] &= ((rows[di, 7] >> back) & 1).astype(bool)
    status = rows[ids, 22]
    require(np.all(status[~offered] == 4) and np.all(status[dp & offered] != 4),
            "Formed stock endpoint disposition disagrees with its sealed offers")

    family = own & ~np.uint32(3)
    source_ballot = recorded_ballots(rows, ids)
    complete = np.ones(len(ids), dtype=bool)
    beaten = np.zeros(len(ids), dtype=bool)
    for child in range(4):
        bidder = family + child
        peer = sibling(bidder)
        bp, _ = reported_indices(owners, bidder)
        pp, _ = reported_indices(owners, peer)
        known = bp & pp
        complete &= known
        bi, pi = np.searchsorted(owners, bidder[known]), np.searchsorted(owners, peer[known])
        forward = keys[bi, 1:] == peer[known, None]
        back_offer = keys[pi, 1:] == bidder[known, None]
        require(np.all(forward.sum(axis=1) == 1) and np.all(back_offer.sum(axis=1) == 1),
                "Visible sibling bidders lack a reciprocal native route")
        bidding = ((rows[bi, 7] >> forward.argmax(axis=1)) & (rows[pi, 7] >> back_offer.argmax(axis=1)) & 1) != 0
        beaten[known] |= bidding & (bidder[known] != own[known]) & (recorded_ballots(rows, bi) > source_ballot[known])
    require(np.all(status[dp & offered & beaten] == 7) and np.all(status[complete & offered & ~beaten] != 7),
            "Formed stock disposition disagrees with the exclusive sibling ballot")

    # A granted route is blocked only by a protected stock or ambiguous endpoint frame.
    granted = (complete & offered & ~beaten)[dp]
    protects = (rows[di, 2] == 2) & (owners[di] != partner[~passive][dp])
    require(np.all(status[dp][granted & protects] == 8) and
            np.all(np.isin(status[dp][granted & ~protects], [1, 5])),
            "Winning formed stock disagrees with the receiving owner's protection")
    ambiguous = granted & ~protects & (status[dp] == 5)
    if mouths is not None and ambiguous.any():
        group = [tuple(row["map"]) for row in chart_catalog()]
        ii, jj = ids[dp][ambiguous], di[ambiguous]
        fa = pointed_frames(group, mouths[ii], mouths[ii, route[dp][ambiguous]])
        fb = pointed_frames(group, mouths[jj], mouths[jj, back[ambiguous]])
        require(np.all((fa < 0) | (fb < 0)), "Admitted endpoint frames were labeled ambiguous")


def check_copy_origins(keys, rows):
    """Use remote records to detect omitted sources wherever the sender also reports."""
    owners = keys[:, 0]
    hi = np.flatnonzero((rows[:, 45] != 255) | (rows[:, 46] != 255))
    hs = rows[hi, 3]
    require(np.all(hs < 3) and np.all(rows[hi, 2] == 2) and np.all(rows[hi, 22] == 3) and
            np.all(rows[hi, 45] < 3) and np.all(rows[hi, 46] < 4), "Invalid original partner copy")
    source = keys[hi, 1 + hs]
    present, si = reported_indices(owners, source)
    require(np.all(source < owners[hi]) and np.all(rows[si, 22] == 1) and np.all(rows[si, 2] == 2) and
            np.all(keys[si, 1 + rows[si, 3]] == owners[hi[present]]), "Original partner copy lacks its source")
    for slot in range(3):
        value = rows[:, 37 + slot]
        incoming = np.flatnonzero(value != 255)
        kind = value[incoming] >> 2
        require(np.all((kind == 2) | (kind == 4)), "Invalid receiving stock copy")
        origin = keys[incoming, 1 + slot]
        present, si = reported_indices(owners, origin)
        require(np.all(sibling(origin) == owners[incoming]) and np.all(rows[si, 22] == 1) and
                np.all(rows[si, 2] == kind[present] // 2) and
                np.all(keys[si, 1 + rows[si, 23]] == owners[incoming[present]]),
                "Receiving stock copy lacks its acquired sibling source")


def chart_catalog():
    with (HERE.parent / "gauge/atomic-rechart.json").open(encoding="utf-8") as file:
        return json.load(file)["port_maps_and_native_word_witnesses"]


def pointed_frames(group, mouths, selected):
    codes = np.column_stack((np.sort(mouths[:, :3], axis=1), selected))
    unique, lookup = np.unique(codes, axis=0, return_inverse=True)
    out = []
    for *triple, pointed in unique.tolist():
        require(len(set(triple)) == 3 and pointed in triple, "Invalid pointed gateway frame")
        try:
            frame = group.index(choose_frame(group, triple, pointed))
        except AmbiguousFrame:
            frame = -1
        out.append(frame)
    return np.asarray(out)[lookup]


def check_spin_clocks(source, r, seed):
    """Replay the matched clock exposure and four port-zero clicks at the acquired trial."""
    lengths = [min(map(len, entry["vertex_generator_words"])) for entry in chart_catalog()]
    travel = 12 * np.asarray(lengths)[r[:, 24] // 2]
    trial = r[:, 29]
    ticks = np.where(trial == 0, 0, np.where(trial > 24, 2, np.where(trial % 2, 1, 11)))
    outward = travel + ticks + 12
    corrected = outward + travel
    exposure = np.ascontiguousarray(r[:, 40:44]).view("<u2")
    require(np.array_equal(exposure, np.column_stack((outward, corrected))),
            "Spin clock exposures disagree with the native chart and trial")
    hand = np.zeros(len(source), dtype=np.uint8)
    for arm, duration in enumerate((outward, corrected)):
        angle = (5 - np.sqrt(5.0)) / 2 * duration * np.pi / 6
        for axis, wave in enumerate((np.cos(angle), np.sin(angle))):
            uniform = (random_words(seed, source, 34 + 2 * arm + axis) >> 11).astype(float) * 2.0**-53
            probability = 1.0 / 6 + wave / (4 * np.sqrt(3.0))
            hand |= (uniform < probability).astype(np.uint8) << (2 * arm + axis)
    require(np.array_equal(hand, r[:, 33]), "Spin clock clicks disagree with the native streams")


def check_charts(receipts, source_keys, target_keys, src_mouths, dst_mouths, available):
    """Reconstruct the signed catalog element on each route with two available endpoint frames."""
    group = [tuple(row["map"]) for row in chart_catalog()]
    signs = np.array([p for g in group for p in (g, inv(g))])
    index = np.arange(len(receipts))
    slot = receipts[:, 23]
    outgoing, incoming = src_mouths[index, slot], src_mouths[index, 3 + slot]
    require(np.all(src_mouths < 12) and np.all(receipts[:, 25] == outgoing) and
            np.all(receipts[:, 26] == incoming) and np.all(receipts[:, 27] == outgoing) and
            np.all(receipts[:, 28] == incoming) and np.all(signs[receipts[:, 24], outgoing] == incoming),
            "Transported catalog mouth disagrees with the source gateway or receipt")
    if not available.any():
        return
    require(np.all(dst_mouths < 12), "Invalid destination mouth triple")
    a = pointed_frames(group, src_mouths[available], outgoing[available])
    b = pointed_frames(group, dst_mouths, incoming[available])
    require(np.all(a >= 0) and np.all(b >= 0), "Acquired stock has an ambiguous pointed gateway frame")
    ascending = source_keys[available] < target_keys[available]
    words = np.column_stack((a, b, ascending))
    strata, selected = np.unique(words, axis=0, return_inverse=True)
    labels = []
    for own, peer, forward in strata:
        start, end = (own, peer) if forward else (peer, own)
        labels.append(2 * group.index(mul(inv(group[end]), group[start])) + int(not forward))
    require(np.array_equal(receipts[available, 24], np.asarray(labels)[selected]),
            "Signed chart disagrees with the independently reconstructed endpoint frames")


def count_panel(keys, rows, seed=None, mouths=None, chart=None):
    """Enroll each reporting acquired strict source once, whether its remote mirrors are in this region or outside."""
    require(rows.shape == (len(keys), 48) and keys.shape == (len(rows), 4) and len(rows) > 0,
            "Unexpected shape for owner or gateway receipts")
    own = keys[:, 0]
    require(np.all(own[1:] > own[:-1]), "Repeated or unsorted reporting address")
    require(np.all((rows[:, 22] >= 1) & (rows[:, 22] <= len(STATUS))) and np.all(rows[:, 2] <= 2),
            "Unknown terminal disposition or primary stock")
    histogram = np.bincount(rows[:, 22], minlength=len(STATUS) + 1)
    acquired = rows[:, 22] == 1
    formed = rows[:, 2] == 2
    require(np.all(rows[acquired, 2] > 0) and np.all(rows[~(acquired & formed), 34:37] == 255),
            "Unenrolled terminal spin bits or unsupported acquisition")
    ids = np.flatnonzero(acquired & formed)
    r = rows[ids]
    held_slot, dest_slot = r[:, 3], r[:, 23]
    require(np.all(held_slot < 3) and np.all(dest_slot < 3) and np.all(r[:, 47] == 1),
            "Invalid original partner or receiver reservation")
    ii = np.arange(len(ids))
    strict = r[ii, 4 + held_slot]
    require(np.all((strict == 18) | (strict == 24)) and np.all(r[:, 1] == 1) and
            np.all(((r[:, 7] >> dest_slot) & 1) == 1) and np.all(((r[:, 7] >> held_slot) & 1) == 1),
            "Missing strict preparation or local enrollment")
    source = own[ids]
    held = keys[ids, 1 + held_slot]
    dest = keys[ids, 1 + dest_slot]
    require(np.all(source < held) and len(np.unique(held)) == len(held) and np.all(source != dest),
            "Repeated held stock, reversed original pair, or self delivery")
    bookings = np.flatnonzero(acquired)
    route = rows[bookings, 23]
    require(np.all(route < 3) and np.all(keys[bookings, 1 + route] == sibling(own[bookings])),
            "Acquisition does not use the native sibling route")
    require(len(np.unique(own[bookings] >> 2)) == len(bookings),
            "Multiple acquisitions claimed the same exclusive sibling reservation")
    third = sibling(own[bookings[~formed[bookings]]])
    protected = np.concatenate((dest[dest != held], third))
    require(not np.isin(held, protected).any(), "A different booking used an original held stock")
    own_axis, held_axis = r[:, 34] & 3, r[:, 34] >> 2
    require(np.all(own_axis < 3) and np.all(held_axis < 3) and np.all(r[:, 24] < 120) and
            np.all(r[:, 29] < 157) and np.all(r[:, 35:37] < 4), "Invalid detector setting or paired outcomes")
    if seed is not None:
        for stream, bound, actual in ((32, 157, r[:, 29]), (52, 3, own_axis), (53, 3, held_axis),
                                      (54, 2, r[:, 35] & 1), (56, 2, r[:, 36] & 1)):
            require(np.array_equal(choices(seed, source, stream, bound), actual),
                    "Detector trial, setting or active coin disagrees with the source stream")
        check_spin_clocks(source, r, seed)
    schedule_control = None
    require(chart is None or seed is not None, "A parity replay requires the native acquisition seed")

    def mirror(target):
        present, pos = reported_indices(own, target)
        reverse = keys[pos, 1:] == source[present, None]
        require(np.all(reverse.sum(axis=1) == 1), "Source and remote gateway do not reciprocate")
        return present, pos, reverse.argmax(axis=1)

    hp, hi, hs = mirror(held)
    if seed is not None:
        source_seed = seed_from_ballot(source, recorded_ballots(rows, ids))
        held_seed = source_seed.copy()
        held_seed[hp] = seed_from_ballot(held[hp], recorded_ballots(rows, hi))
        require(np.all(source_seed == seed) and np.all(held_seed == seed),
                "A cut-zero source or held ballot disagrees with the scheduling seed")
        if chart is not None:
            schedule_control = check_parity(source, r, source_seed, held_seed, chart)
    expected_held = (r[hp, 35] >> 1) | ((r[hp, 36] >> 1) << 1)
    require(np.all(rows[hi, 2] == 2) and np.all(rows[hi, 22] == 3) and np.all(rows[hi, 3] == hs) and
            np.all(rows[hi, 4 + hs] == np.where(strict[hp] == 18, 24, 18)) and
            np.all(rows[hi, 45] == held_axis[hp]) and np.all(rows[hi, 46] == expected_held),
            "Original partner preparation, axis or outcome copy disagrees")
    dp, di, ds = mirror(dest)
    if mouths is not None:
        require(mouths.shape == (len(keys), 6), "Invalid packed gateway table")
        require(np.all(mouths[di, ds] == mouths[ids[dp], 3 + dest_slot[dp]]) and
                np.all(mouths[di, 3 + ds] == mouths[ids[dp], dest_slot[dp]]),
                "The two endpoint mouth receipts do not reciprocate")
        check_charts(r, source, dest, mouths[ids], mouths[di], dp)
    expected_dest = 16 | ((r[dp, 35] & 1) << 1) | (r[dp, 36] & 1)
    require(np.all(rows[di, 37 + ds] == expected_dest) and np.all((rows[di, 7] >> ds) & 1) and
            np.all((rows[di, 2] != 2) | (dest[dp] == held[dp])), "Receiving stock or copy disagrees")
    check_copy_origins(keys, rows)
    check_grants(keys, rows, mouths)
    counts = np.zeros(SHAPE, dtype=np.int64)
    for arm in (0, 1):
        np.add.at(counts, (r[:, 24], r[:, 29], own_axis, held_axis, arm, r[:, 35 + arm]), 1)
    return counts, {
        "reporting_owners": len(rows), "formed_reporting_ends": int(formed.sum()), "acquired_pairs": len(ids),
        "acquired_held_code": int(acquired.sum()) - len(ids),
        "dispositions": {name: int(histogram[i]) for i, name in STATUS.items()},
        "destination_is_original": int(np.count_nonzero(held == dest)),
        "destination_is_third": int(np.count_nonzero(held != dest)),
        "held_copy_verified": int(hp.sum()), "held_copy_outside": int((~hp).sum()),
        "receiver_copy_verified": int(dp.sum()), "receiver_copy_outside": int((~dp).sum()),
        "two_endpoint_charts_reconstructed": int(dp.sum()) if mouths is not None else 0,
        "native_parity_coins_verified": 2 * len(ids) if chart is not None else 0,
        "known_schedule_control": schedule_control,
        "reassigned_idle": wrong_partner_idle(r, source),
    }


def archive_members(root, region, fetch=False):
    """Fetch only the frozen region if requested and verify its manifest before following paths."""
    folder = Path(root) / region
    def member(name, size, digest):
        path = folder / name
        if fetch and not path.exists():
            from urllib.request import urlopen

            with urlopen(f"{BASE}/{region}/{name}", timeout=120) as response:
                body = response.read(size + 1)
            require(len(body) <= size and hashlib.sha256(body).hexdigest() == digest,
                    "Downloaded member exceeds its bound or differs from its digest")
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(body)
        return path

    raw = member("manifest.json", 4 << 20, MANIFESTS[region]).read_bytes()
    require(hashlib.sha256(raw).hexdigest() == MANIFESTS[region], "Unrecognized archive manifest")
    manifest = json.loads(raw)
    entries = manifest["shards"] if region == "level202" else manifest["shards"][:1]
    return manifest, [(e, member(e["path"], e["bytes"], e["sha256"])) for e in entries]


def decode_region(root, region, *, fetch=False):
    """Use <root>/<run>/manifest.json and records/*.jlh downloaded from BASE."""
    manifest, members = archive_members(root, region, fetch)
    entries = [e for e, _ in members]
    size = sum(e["count"] for e in entries)
    keys, rows = np.empty((size, 4), dtype=np.uint32), np.empty((size, 48), dtype=np.uint8)
    mouths = np.empty((size, 6), dtype=np.uint8)
    at = 0
    for e, path in members:
        require(at == e["first"], "Inconsistent reporting ordinal")
        for block in shard_frames(path.read_bytes(), e):
            end = at + len(block)
            keys[at:end], rows[at:end], mouths[at:end] = block["keys"], block["receipt"], block["mouths"]
            at = end
    require(at == size, "Incomplete reporting region")
    counts, ledger = count_panel(keys, rows, manifest["provenance"]["seed"], mouths, measured_chart()[0])
    ledger.update(manifest_sha256=MANIFESTS[region], verified_shards=len(entries),
                  compressed_bytes=sum(e["bytes"] for e in entries),
                  counts_le_i64_sha256=counts_hash(counts))
    return counts, ledger


def read_region(root, region, *, fetch=False):
    counts, ledger = decode_region(root, region, fetch=fetch)
    require(ledger == published_ledger(region), "Decoded native archive differs from the deposited counts or ledger")
    return counts, ledger


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive_directory", type=Path)
    parser.add_argument("--fetch", action="store_true", help="Download missing declared shards after digest checks")
    args = parser.parse_args()
    for region in MANIFESTS:
        _, ledger = read_region(args.archive_directory, region, fetch=args.fetch)
        print(region, json.dumps(ledger, sort_keys=True))
