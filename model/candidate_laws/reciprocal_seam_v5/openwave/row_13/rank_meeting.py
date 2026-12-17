"""Every rank boundary on the occupied v5 World ten, with fresh terminal copies."""

import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations

import numpy as np

from . import outward as o

SHIFT = (0, 1, 1, 1, 1, 2, 2, 2, 1)


def certificate():
    """Unroll both reflected choices of the inward turn into 32nds."""
    weights = Counter()

    def expand(t, a, b, weight):
        # Endpoints in the six possible seats relative to this rank.
        if b == a + 1:
            visit = t - (t - a) % 2
            weights[visit, a] += weight / 2
            weights[visit, 4 - a] += weight / 2
            return
        right = a + b <= 5
        edge = b - 1 if right else a
        visit = t - (t - edge) % 2
        other = 2 * visit + 1 - t
        left, last = (a, b - 1) if right else (a + 1, b)
        expand(t, left, last, weight * 5 / 2)
        expand(other, left, last, weight * 7 / 2)
        peer = a if right else b
        moved = peer + (1 if (peer - visit) % 2 == 0 else -1)
        if 0 <= moved <= 5:
            i, j = (moved, last) if right else (left, moved)
            assert (j - i, min(i, 5 - j)) < (b - a, min(a, 5 - b))
            expand(other, i, j, weight * 7 / 2)

    for a, b in combinations(range(6), 2):
        expand(0, a, b, F(32))
    assert all(v.denominator == 1 for v in weights.values())
    return {k: int(v) for k, v in weights.items()}


def calendar(layers):
    """Map the two alternating layers back to the original four-count clocks."""
    return [
        4 * delay + next(t for t, row in enumerate(layers) if k in row)
        for k, delay in enumerate(SHIFT)
    ]


def tickets(offset, stamps):
    """One count per possible appointment. Simultaneous meeting sites are exclusive."""
    slots = Counter()
    for (visit, k), weight in certificate().items():
        count = 4 * ((visit + offset) // 2) + stamps[k + offset]
        slots[count] = max(slots[count], weight)
    shift = 4 * (min(slots) // 4)
    return [slots[i + shift] for i in range(max(slots) - shift + 1)]


def starts(g, ref, arm, held):
    line, _ = o.c.profile.line(
        g,
        {"unit": ref["unit"], arm: {"phase": ref[arm]["duration_and_phase"][1]}},
        arm,
        held,
    )
    split = np.zeros_like(line)
    layout = (1, 1, 1, 5, 4, 9 - held, 1, 1, 1, held)
    (idx,) = np.flatnonzero((g.data[0] == layout).all(axis=1))
    split.reshape(-1, 5)[idx] = g.det
    return np.column_stack([line, split])


def report():
    ref = json.loads((o.c.profile.HERE / "profile.json").read_bytes())
    assert ref["manifest"] == o.c.guide.stream.PIN
    assert sha256(o.c.profile.ARCHIVE.read_bytes()).hexdigest() == ref["guide_sha256"]
    layers = o.schedule()
    stamps = calendar(layers)
    weights = tickets(2, stamps)
    g = o.c.profile.source.guide(False)
    frame = o.c.embedding(g)
    repeat = np.array([len(set(word[:3])) < 3 for word in o.c.WORDS])
    form = frame[repeat].T @ frame[repeat]
    seats = np.nonzero(g.data[0] == 1)[1].reshape(-1, 6)

    def rate(x, match):
        y = x.reshape(-1, 5, x.shape[1])[match]
        return (np.conj(y) * (form @ y)).real.sum(axis=(0, 1))

    starts_np = np.column_stack([starts(g, ref, "N", 4), starts(g, ref, "P", 5)])
    out = {
        "manifest": ref["manifest"],
        "guide_sha256": ref["guide_sha256"],
        "homes": o.c.guide.PATH,
        "layers": layers,
        "tickets_34": weights,
        "unit": o.UNIT,
        "columns": ["N_line", "N_split", "P_line", "P_split"],
        "rows": ["meeting", "meeting_and_repeat_before", "meeting_and_repeat_after"],
        "trials": {},
    }
    for name, omit in (("full", ()), ("one_wait", (3,)), ("spacer", (3, 4))):
        gates = [g.layer(tuple(k for k in row if k not in omit)) for row in layers]
        x = starts_np
        rows = []
        for t in range(len(weights)):
            layer = t % 4
            match = (seats[:, 3] == seats[:, 2] + 1) & np.isin(
                seats[:, 2], layers[layer]
            )
            y = gates[layer] @ x
            meeting = (abs(x.reshape(-1, 5, 4)[match]) ** 2).sum(axis=(0, 1))
            rows.append([meeting, rate(x, match), rate(y, match)])
            x = y
        assert np.max(abs(np.linalg.norm(x, axis=0) - 1)) < 1e-11
        out["trials"][name] = {
            "first_D": o.c.profile.record(rows[3]),
            "lottery": o.c.profile.record(np.average(rows, axis=0, weights=weights)),
        }
    return out


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
