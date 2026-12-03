"""Reproduce the two held repeat-pair series from the released first observer shards."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import struct
import zlib

import numpy as np


SHARDS = {
    "level13": (17193009, "34b02e8cb0517cbf43320f80d06aa62d80263bfbb9eed8bc96d35e37ce34e0cd"),
    "level202": (17182699, "dd405b92110c301cdeefc85c677aa7200d8c64194fbea100f1b4d985af9b72d2"),
}
HEADER = struct.Struct("<8sHHHII")


def decode(path, run):
    packed = path.read_bytes()
    if (len(packed), sha256(packed).hexdigest()) != SHARDS[run]:
        raise ValueError("Wrong first shard for this run")
    # Each frame contains a 4-byte owner offset, three 4-byte neighbour offsets,
    # six gateway port bytes and the 18-byte scientific record for each owner.
    magic, width, record_bytes, stride, frame_rows, count = HEADER.unpack_from(packed)
    if (magic, width, record_bytes, stride, frame_rows, count) != (b"JLAWFRM1", 4, 18, 40, 4096, 2**20):
        raise ValueError("Unexpected joined-law frame format")
    frames = count // frame_rows
    offsets = [struct.unpack_from("<I", packed, HEADER.size + 8*k+4)[0] for k in range(frames)]
    offsets.append(struct.unpack_from("<I", packed, HEADER.size + 8*frames)[0])
    if offsets[-1] != len(packed):
        raise ValueError("Truncated shard")
    data = b"".join(zlib.decompress(packed[a:b]) for a, b in zip(offsets, offsets[1:]))
    body = np.frombuffer(data, np.uint8).reshape(count, stride)
    # Owner offsets share a common address base within a run.
    keys = np.ascontiguousarray(body[:, :16]).view(">u4").reshape(count, 4)
    return keys, body[:, 16:19], body[:, 19:22], body[:, -18:]


def audit(keys, ports, peer_ports, rows, start, stop):
    """Include every lower-end repeat booking in this original reporting interval."""
    if not 0 <= start < stop <= len(rows):
        raise ValueError("Invalid source interval")
    if (rows.shape != (len(rows), 18) or rows.dtype != np.uint8
            or keys.shape != (len(rows), 4) or not np.issubdtype(keys.dtype, np.integer)
            or ports.shape != (len(rows), 3) or peer_ports.shape != ports.shape
            or ports.dtype != np.uint8 or peer_ports.dtype != np.uint8):
        raise ValueError("Invalid observer record or chart layout")
    if (np.any(keys[:, 0, None] == keys[:, 1:]) or np.any(np.diff(np.sort(keys[:, 1:], axis=1), axis=1) == 0)
            or np.any(ports >= 12) or np.any(peer_ports >= 12)
            or np.any(np.diff(np.sort(ports, axis=1), axis=1) == 0)):
        raise ValueError("Invalid physical gateway ports or neighbours")
    colors = np.stack([(rows[:, 17] >> (2*s)) & 3 for s in range(3)], axis=1)
    if (not np.all(np.sort(colors, axis=1) == [0, 1, 2]) or np.any(rows[:, 17] >= 64)
            or not np.all(keys[1:, 0] > keys[:-1, 0])):
        raise ValueError("Invalid matching or owner order")
    slots = np.argsort(colors, axis=1)
    lookup = {int(key): i for i, key in enumerate(keys[:, 0])}
    within = keys[start:stop]
    lower = within[:, 0, None] < within[:, 1:]

    def follow(owner, colour):
        slot = slots[owner, colour]
        peer = lookup.get(int(keys[owner, 1 + slot]))
        if peer is not None:
            back = slots[peer, colour]
            if (keys[peer, 1 + back] != keys[owner, 0] or ports[peer, back] != peer_ports[owner, slot]
                    or peer_ports[peer, back] != ports[owner, slot]):
                raise ValueError("Nonreciprocal booked flight or contact")
        return peer

    def receipt(owner, slot, colour, is_lower):
        primary = int(rows[owner, 3 + slot])
        repeat = int(rows[owner, 6 + slot])
        prior, status = (x >> 2 & 3 for x in (primary, repeat))
        if (primary >> 5 > 3 or prior not in (0, 1)
                or int(rows[owner, 2]) >> (2 * (primary >> 5)) & 3 != slot
                or repeat >> 5 != colour or status > 2 or (status == 2) != (prior == 1)):
            raise ValueError("Invalid booked primary or repeat service")
        for entry, result in ((primary, prior), (repeat, status)):
            load = entry & 3
            if (load > 2 or (result == 1 and load == 1)
                    or bool(entry & 16) != (is_lower == (result != 0))):
                raise ValueError("Inconsistent local input or completion witness")
        return primary, repeat

    # Validate all available two-end bookings before deciding which formed a
    # pair. Editing one strict tag into a quiet tag must not remove a trial.
    dispositions = [0, 0, 0]
    missing_formation = 0
    births = []
    for local, slot in np.argwhere(lower):
        left = start + local
        colour = int(colors[left, slot])
        lp, lr = receipt(left, slot, colour, True)
        status = lr >> 2 & 3
        dispositions[status] += 1
        right = follow(left, colour)
        if right is None:
            missing_formation += int(status == 1)
            continue
        back = slots[right, colour]
        rp, rr = receipt(right, back, colour, False)
        mark = int({lp & 3, rp & 3} == {0, 2})
        expected = 2 if mark else int({lr & 3, rr & 3} == {0, 2})
        if (lp >> 5 != rp >> 5 or any(p >> 2 & 3 != mark for p in (lp, rp))
                or status != expected or rr >> 2 & 3 != expected):
            raise ValueError("The live guard and the two service records disagree")
        if status == 1:
            births.append((left, right, colour, lr & 3))

    # Bind each claimed input to the preceding local measurement, even when
    # two ends agree on an altered receipt. A strict service leaves unit load.
    if np.any(rows[:, 0] > 6) or np.any(rows[:, 11] > 2):
        raise ValueError("Invalid prepared material or cut-seven arrival")
    material = (rows[:, 0] != 0).astype(np.uint8) + (rows[:, 0] == 6)
    for stage in range(4):
        vote = rows[:, 2] >> (2 * stage) & 3
        for slot in range(3):
            event = rows[:, 3 + slot]
            served = event >> 5 == stage
            if np.any(served & ((vote != slot) | (event & 3 != material))):
                raise ValueError("Discontinuous primary service or load")
            material[served & ((event >> 2 & 3) == 1)] = 1
    material = rows[:, 11].copy()
    owners = np.arange(len(rows))
    for colour in range(3):
        event = rows[owners, 6 + slots[:, colour]]
        if np.any(event & 3 != material):
            raise ValueError("Discontinuous repeat-service load")
        material[(event >> 2 & 3) == 1] = 1

    outcomes = Counter()
    separated = 0
    groups = defaultdict(list)
    used = set()
    for left, right, colour, load in births:
        ends = [left, right]
        flight_ok = True
        for step in range(3):
            ends = [None if who is None else follow(who, step) for who in ends]
            for who in ends:
                if who is not None:
                    arrival = rows[who, 12 + step]
                    if arrival > 2:
                        raise ValueError("Invalid covered arrival")
                    flight_ok &= arrival == 1
        if None in ends:
            outcomes["outside flight coverage"] += 1
            continue
        a, b = ends
        if a == b or used.intersection(ends):
            raise ValueError("A terminal stock cannot supply two enrolled trials")
        used.update(ends)
        separated += int(not ({a, b} & {left, right}) and keys[a, 0] not in keys[b, 1:])
        for who in ends:
            sector, word = rows[who, 16], rows[who, 15]
            if sector > 3 or (word > 7 if sector == 2 else word != 255):
                raise ValueError("Malformed weak terminal or nonweak terminal record")
        if not flight_ok:
            outcomes["failed flight"] += 1
        elif any(rows[who, 16] != 2 for who in ends):
            outcomes["other terminal sector"] += 1
        else:
            outcomes["weak pair"] += 1
            groups[colour, load].append((int(rows[a, 15]), int(rows[b, 15])))

    matched, shuffled = Counter(), Counter()
    eligible_control = 0
    for group in groups.values():
        size = len(group)
        for i, (x, y) in enumerate(group):
            matched.update(axis for b, axis in enumerate("XYZ") if (x ^ y) & (1 << b))
            if size > 1:
                # Preserve the cut, matching and prewrite orientation.
                other = group[(i - size//2) % size][1]
                shuffled.update(axis for b, axis in enumerate("XYZ") if (x ^ other) & (1 << b))
                eligible_control += 1
    traced = len(births) - outcomes["outside flight coverage"]
    return {"source_ordinals_half_open": [start, stop],
            "lower_end_quiet_strict_refused": dispositions,
            "missing_formation_partner": missing_formation,
            "missing_flight_or_terminal": outcomes["outside flight coverage"],
            "traced": traced, "outside_formation_and_nonadjacent": separated,
            "traced_outcomes": {name: outcomes[name] for name in ("failed flight", "other terminal sector", "weak pair")},
            "matched_opposite_X_Y_Z": [matched[a] for a in "XYZ"],
            "shuffled_eligible": eligible_control, "shuffled_opposite_X_Y_Z": [shuffled[a] for a in "XYZ"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", choices=SHARDS)
    parser.add_argument("first_shard", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(*decode(args.first_shard, args.run), 65536, 131072), indent=2))
