"""Generate two observers' first 256 credits without using a native history or checkpoint."""

from collections import Counter
import numpy as np


def predict(mesh, observers, limit):
    # The full cold opening puts four units at each working station. Keep one
    # parked there and move each other unit with the common occupation rule.
    assert np.all(mesh.stock[mesh.active] >= 1)
    number = np.maximum(mesh.stock - 1, 0)
    ready = mesh.hand.copy()
    mask = mesh.mask.copy()
    sites = np.arange(mesh.sink + 1)
    credit = {s: 0 for s in observers}
    books = {s: bytearray() for s in observers}
    reciprocal = np.full((mesh.sink + 1, 3), -1, dtype=np.int8)
    for door in range(3):
        for slot in range(3):
            working = mesh.active & (mesh.near[:, door] != mesh.sink)
            reads_sender = mesh.priority[mesh.near[:, door], slot] == sites
            reciprocal[working & reads_sender, door] = slot
    assert np.all(reciprocal[mesh.active[:, None] & (mesh.near != mesh.sink)] >= 0)
    lane = 0
    while min(credit.values()) < limit:
        senders = sites[(number > 0) & mesh.active & (sites % 2 == lane)]
        counts = np.minimum(3, number[senders])
        # -1 marks no signal. A zero-mask payment is a real event.
        intake = np.full((len(sites), 3), -1, dtype=np.int16)
        for offset in range(3):
            u = senders[counts > offset]
            doors = (ready[u] + offset) % 3
            dest = mesh.near[u, doors]
            for s in observers:
                if credit[s] < limit and (s % 2) == lane and number[s] > offset:
                    books[s].append(8 * int(mask[s]) + (int(ready[s]) + offset) % 3)
            live = dest != mesh.sink
            intake[dest[live], reciprocal[u[live], doors[live]]] = mask[u[live]]
        ready[senders] = (ready[senders] + counts) % 3
        number[senders] -= counts
        for slot in range(3):
            dest = sites[intake[:, slot] >= 0]
            received = intake[dest, slot].astype(np.uint8)
            number[dest] += 1
            mask[dest] |= received
            for s in observers:
                if credit[s] < limit and intake[s, slot] >= 0:
                    books[s].append(8 * int(intake[s, slot]) + 3 + slot)
                    credit[s] += 1
        lane = 1 - lane
        assert np.any(number[mesh.active]) or min(credit.values()) == limit
    return {str(s): bytes(raw) for s, raw in books.items()}


def compare(bank, forecasts, limit):
    out = {}
    for label, raw in forecasts.items():
        site = int(label)
        b = bank.tape[bank.start[site] : bank.start[site + 1]]
        stop = np.flatnonzero((b & 7) >= 3)[limit - 1] + 1
        assert b[:stop].tobytes() == raw
        arrived = [w for w in raw if (w & 7) >= 3]
        assert len(arrived) == limit
        hist = Counter(w >> 3 for w in arrived)
        best, count = hist.most_common(1)[0]
        out[label] = dict(
            words=len(raw),
            credits=limit,
            maskHistogram=dict(sorted(hist.items())),
            bestConstant=best,
            bestConstantErrors=limit - count,
            fullPredictedBookHex=raw.hex(),
        )
    return out
