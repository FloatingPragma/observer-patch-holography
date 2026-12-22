"""Four seam readings per local departure, from a checked full delivery."""

from pathlib import Path

import numpy as np

from ...chime import sphere, memory
from .. import window
from ..seat_clock import clock, packet
from ..seat_wave import settle

HERE = Path(__file__).parent


def depart(words, partners):
    """A only. Return the first transfer if all peers through it are singles."""
    q = int(words[0]) // 27 - 1
    if q:
        for word, b in zip(words, partners, strict=True):
            if int(word) // 9 % 3 != 1:
                break
            if int(word) // 3 % 3 == 1:
                return int(b), q
    return None


def departures(words, lab):
    for t in range(1, len(words) - 1):
        for a in np.flatnonzero(words[t, :, 0] // 27 != 1).tolist():
            out = depart(words[t, a], lab[t, a])
            if out:
                yield t, a, *out


def prefix(key):
    h, tape, signs = clock.read(key)
    words = sphere._codes(h).reshape(len(h["neighbors"]), -1, 3).transpose(1, 0, 2)
    return h, tape, signs, words


def replay(key):
    path, pin, _, n = packet.CASES[key]
    h, tape, _, words = prefix(key)
    [(name, info, full)] = settle.verified(path, {key: int(key)}, pin())
    other, reports = window.through(info, full, n)
    if name != key or h != other or "seed" in info:
        raise ValueError("different delivery")
    for k in tape:
        np.testing.assert_array_equal(tape[k], reports[k], strict=True)
    # The complete receipt includes all hand reports. They play no role here.
    rows = h["neighbors"]
    ids = memory.chart(h)[2]

    def meter(t, i, j):
        return (1 if i < j else -1) * full["close"][t, ids[i, rows[i].index(j)]]

    result = []
    for t, a, b, q in departures(words, tape["lab"]):
        before = meter(t - 1, a, b)
        rest = [meter(t, b, j) for j in rows[b] if j != a]
        result.append(
            [before, meter(t, a, b), *rest]
            if q * before < 0.5
            else [before, 0.0, 0.0, 0.0]
        )
    return np.array(result)


if __name__ == "__main__":
    for key in packet.CASES:
        m = replay(key)
        dest = HERE / f"{key}.npz"
        if dest.exists():
            with np.load(dest, allow_pickle=False) as frozen:
                np.testing.assert_array_equal(frozen["meters"], m, strict=True)
        else:
            np.savez_compressed(dest, meters=m)
        print(key, m.shape, dest.stat().st_size, packet.s.s.digest(dest), flush=True)
