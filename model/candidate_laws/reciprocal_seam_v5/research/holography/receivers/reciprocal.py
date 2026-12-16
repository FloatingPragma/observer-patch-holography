"""Verify the local return slot, including a one-bit rescue for unresolved pairs."""

import numpy as np


def slots(owner, index, ends, tape):
    peers = ends[owner]
    k = np.minimum(peers, len(index) - 1)
    active = (peers < len(index)) & (tape[owner, :3] != -128) & (index[k] >= 0)
    out = np.full(peers.shape, 3, dtype=np.int32)
    for j in range(3):
        mask = active[:, j]
        selected = k[mask, j]
        peers_of_peers = ends[selected]
        match = peers_of_peers == owner[mask, None]
        assert np.all(match.sum(axis=1) == 1)
        back = match.argmax(axis=1)
        assert np.array_equal(tape[selected, back], -tape[owner[mask], j])
        out[mask, j] = back
    return out


def rescue(todo, labels, index, ends, tape, home, data):
    assert len(todo) % 2 == 0
    assert np.array_equal(labels[todo[::2]], labels[todo[1::2]])
    own = home[todo]
    back = slots(own, index, ends, tape)
    same = ends[own[::2]] == ends[own[1::2]]
    ok = same & (back[::2] != back[1::2]) & (back[::2] != 3) & (back[1::2] != 3)
    fixed = np.flatnonzero(ok.any(axis=1))
    witnesses = []
    for i in fixed[:4]:
        k = ok[i].argmax()
        a, b = own[2 * i : 2 * i + 2]
        common = index[ends[a, k]]
        witnesses.append(
            [
                int(data["k"][index[a]]),
                int(data["k"][index[b]]),
                int(data["k"][common]),
                int(k),
                int(back[2 * i, k]),
                int(back[2 * i + 1, k]),
            ]
        )
    return {
        "pairs": len(todo) // 2,
        "common_peer": len(fixed),
        "different_slot": int(np.any(back[::2] != back[1::2], axis=1).sum()),
        "witness": witnesses,
    }
