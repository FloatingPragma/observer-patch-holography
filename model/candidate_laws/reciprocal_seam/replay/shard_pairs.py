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
    colors = np.stack([(rows[:, 17] >> (2*s)) & 3 for s in range(3)], axis=1)
    if (not np.all(np.sort(colors, axis=1) == [0, 1, 2]) or np.any(rows[:, 17] >= 64)
            or not np.all(keys[1:, 0] > keys[:-1, 0])):
        raise ValueError("Invalid matching or owner order")
    slots = np.argsort(colors, axis=1)
    lookup = {int(key): i for i, key in enumerate(keys[:, 0])}
    within = keys[start:stop]
    lower = within[:, 0, None] < within[:, 1:]
    repeats = rows[start:stop, 6:9]
    status = (repeats >> 2) & 3
    if np.any(status[lower] > 2):
        raise ValueError("Invalid completion on a reported lower end")
    dispositions = np.bincount(status[lower], minlength=3)
    births = np.argwhere(lower & (status == 1))
    complete_sources = 0
    separated = 0
    groups = defaultdict(list)

    def follow(owner, colour):
        slot = slots[owner, colour]
        peer = lookup.get(int(keys[owner, 1 + slot]))
        if peer is not None:
            back = slots[peer, colour]
            if (keys[peer, 1 + back] != keys[owner, 0] or ports[peer, back] != peer_ports[owner, slot]
                    or peer_ports[peer, back] != ports[owner, slot]):
                raise ValueError("Nonreciprocal booked flight or contact")
        return peer

    for local, slot in births:
        left = start + local
        colour = colors[left, slot]
        left_receipt = int(repeats[local, slot])
        right = follow(left, colour)
        if right is None:
            continue
        back = slots[right, colour]
        right_receipt = int(rows[right, 6 + back])
        if (right_receipt >> 2 & 3 != 1 or left_receipt >> 5 != colour or right_receipt >> 5 != colour
                or {left_receipt & 3, right_receipt & 3} != {0, 2}
                or not left_receipt & 16 or right_receipt & 16
                or rows[left, 3 + slot] >> 2 & 3 or rows[right, 3 + back] >> 2 & 3):
            raise ValueError("Strict repeat needs two complementary receipts after a quiet contact")
        complete_sources += 1
        ends = [left, right]
        for step in range(3):
            ends = [None if who is None else follow(who, step) for who in ends]
            if any(who is not None and rows[who, 12 + step] != 1 for who in ends):
                raise ValueError("A traced flight did not carry a measured single stock")
        if None in ends:
            continue
        a, b = ends
        if a == b or any(rows[who, 16] != 2 or rows[who, 15] > 7 for who in ends):
            raise ValueError("An enrolled pair lacks two distinct weak terminal records")
        separated += int(not ({a, b} & {left, right}) and keys[a, 0] not in keys[b, 1:])
        groups[int(colour), left_receipt & 3].append((int(rows[a, 15]), int(rows[b, 15])))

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
    traced = sum(len(group) for group in groups.values())
    return {"source_ordinals_half_open": [start, stop],
            "lower_end_quiet_strict_refused": dispositions.tolist(),
            "missing_formation_partner": len(births) - complete_sources,
            "missing_flight_or_terminal": complete_sources - traced,
            "traced": traced, "outside_formation_and_nonadjacent": separated,
            "matched_opposite_X_Y_Z": [matched[a] for a in "XYZ"],
            "shuffled_eligible": eligible_control, "shuffled_opposite_X_Y_Z": [shuffled[a] for a in "XYZ"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", choices=SHARDS)
    parser.add_argument("first_shard", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(*decode(args.first_shard, args.run), 65536, 131072), indent=2))
