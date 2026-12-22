"""Addressed journal transfer. No field variables, amplitudes or positions."""

from __future__ import annotations

from hashlib import sha256

import numpy as np

from . import memory, sphere


def packets(log, tape):
    """The two directions of a seam share a pointer with opposite signs.

    A corner register is read once by its surrounding homes. The lowest origin
    relays that shared record. The explicit tag in each round is the local
    count of the complete difference, rate, difference sequence.
    """
    _, _, slot, sign = memory.chart(log)
    owners = {}
    for i, row in enumerate(log["faces"]):
        for v in row:
            owners.setdefault(v, i)
    codes = sphere._codes(log)
    m = len(tape["edge"])
    for i, row in enumerate(log["faces"]):
        vert = [v for v in row if owners[v] == i]
        yield dict(
            home=i,
            corners=row,
            neighbors=log["neighbors"][i],
            exchange=codes[i],
            reports=tape["edge"][:, :, slot[i]] * sign[i],
            served=vert,
            rate=tape["rate"][:, vert],
            early=tape["early"][vert],
            kick=tape["kick"][vert],
            late=tape["late"][vert],
            early_count=m,
            late_count=m + int(tape["lag"]),
        )


def receive(log, local, receiver=0):
    """One immutable packet per origin. Flood references, dereference at receiver."""
    by_origin = {p["home"]: p for p in local}
    links = [p["neighbors"] for p in local]
    if len(by_origin) != len(links):
        raise ValueError("duplicate home")
    known = [1 << i for i in range(len(links))]
    inbox = [by_origin[receiver]]
    routes = [[receiver, 0, None]]
    version = 0
    # The stored references are lossless handles to payloads, not a bandwidth claim.
    while min(known) != (1 << len(known)) - 1:
        version += 1
        new = known.copy()
        for i, peers in enumerate(links):
            for peer in peers:
                if i == receiver:
                    delta = known[peer] & ~new[i]
                    while delta:
                        tag = delta & -delta
                        origin = tag.bit_length() - 1
                        inbox.append(by_origin[origin])
                        routes.append([origin, version, peer])
                        delta ^= tag
                new[i] |= known[peer]
        if new == known:
            raise ValueError("incomplete journal")
        known = new
    if receiver == 0 and routes != log["flood"]["observer_0_arrivals"]:
        raise ValueError("arrival mismatch")
    return inbox, routes


def unpack(inbox):
    """Rebuild graph, source and field tapes using only received packets."""
    ordered = sorted(inbox, key=lambda p: p["home"])
    if [p["home"] for p in ordered] != list(range(len(ordered))):
        raise ValueError("incomplete origins")
    faces = [p["corners"] for p in ordered]
    level = 0
    while 20 * 4**level < len(faces):
        level += 1
    if len(faces) != 20 * 4**level or sphere.adjacency(faces) != [
        p["neighbors"] for p in ordered
    ]:
        raise ValueError("incomplete sphere")
    codes = np.stack([p["exchange"] for p in ordered]).astype(int)
    gain = (
        codes[:, -1] // 3 % 3 - codes[:, -3] // 27
        if codes.size
        else np.zeros(len(faces))
    )
    received = dict(level=level, faces=faces, last_pass_gain=gain.tolist())
    edges, area, slots, directions = memory.chart(received)
    m = ordered[0]["early_count"]
    lag = ordered[0]["late_count"] - m
    if (m, lag) != (memory.settings(level)[1], 2**level):
        raise ValueError("clock calibration")
    field = dict(
        edge=np.empty((m, 2, len(edges))),
        rate=np.empty((m, len(area))),
        early=np.empty(len(area)),
        kick=np.empty(len(area)),
        late=np.empty(len(area)),
        lag=np.array(lag),
    )
    seen = set()
    done = set()
    for i, pkt in enumerate(ordered):
        if (pkt["early_count"], pkt["late_count"]) != (m, m + lag):
            raise ValueError("mismatched probe counts")
        for s, side in enumerate(slots[i]):
            reading = pkt["reports"][:, :, s] * directions[i, s]
            if side in seen and not np.array_equal(reading, field["edge"][:, :, side]):
                raise ValueError("opposing reports disagree")
            field["edge"][:, :, side] = reading
            seen.add(side)
        v = pkt["served"]
        if not set(v).issubset(faces[i]) or done.intersection(v):
            raise ValueError("corner custody")
        done.update(v)
        for name in ("rate", "early", "kick", "late"):
            field[name][..., v] = pkt[name]
    if len(done) != len(area) or len(seen) != len(edges):
        raise ValueError("missing reading")
    return received, field


def audit(log, tape, receiver=0):
    local = list(packets(log, tape))
    inbox, routes = receive(log, local, receiver)
    received, field = unpack(inbox)
    h = sha256()
    for name, val in field.items():
        if not np.array_equal(tape[name], val):
            raise ValueError("reconstruction error")
        h.update(val.astype("<f8").tobytes())
    if received["last_pass_gain"] != log["last_pass_gain"]:
        raise ValueError("load history mismatch")
    return (
        received,
        field,
        dict(
            receiver=receiver,
            origins=len(routes),
            last_receipt=routes[-1][1],
            shared_edges=field["edge"].shape[2],
            delivered_meter_values=int(field["edge"].size + field["rate"].size),
            payload_sha256=h.hexdigest(),
        ),
    )
