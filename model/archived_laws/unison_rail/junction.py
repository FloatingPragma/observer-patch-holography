"""What impulse must a charge receive when a home uses all three exits?"""

import json
from pathlib import Path
import sys
import numpy as np
from ..unison_tally.meters import require, OPEN, OTHER
from ..unison_aperture.inverse import obs
from ..unison_return_field.replay import delivered
from .law import LAW, WIDTH, settings, PANELS

U = 1_000_000


def lower_bound(momenta):
    """The squared changes sum to at least three after division by p²."""
    require(
        len(momenta) == 3 and min(p.l for p in momenta) > 0, "three nonzero passages"
    )
    return (3 / sum(1 / (p * p) for p in momenta)).root().l


def crossing(before, a, b, forward, out):
    if min(-a[2], b[2], a[1], b[1]) < 100 or a[9] or b[9]:
        return
    if (
        before[10] != U
        or b[10] != U
        or min(before[8], b[8], U - before[8], U - b[8]) < 10
    ):
        return
    q = 1 if b[3] > 0 else -1
    require(
        all(v[3] == v[2] * q and abs(v[14] - v[15] - v[3]) <= 1 for v in (a, b)),
        "current",
    )
    require(abs(a[1] + b[1] - U) <= 1 and abs(a[25]) == U, "crossing")

    def reading(leg):
        x, t = obs(leg[2] / U), obs(leg[1] / U)
        start, end = obs(leg[14] / U), obs(leg[15] / U)
        return x / t, q * (start + end) * t / 2, (start * start - end * end) / 2

    v, f, w = reading(a)
    y, g, z = reading(b)
    # First infer the momentum from power, work and the two transfers.
    energy = (obs(before[11] / U) + w).common(obs(b[11] / U) - z)
    first = -(v * energy + f * (1 - v * v) / 2)
    last = y * energy - g * (1 - y * y) / 2
    # Now ignore both powers and both transfers. Use the beam differences
    # and measured pilot for the turn before entering.
    pin = -(int(a[25] // U) * forward * obs(before[16] / U) + f)
    pout = out * obs(b[16] / U) - g
    p = first.common(last).common(pin).common(pout)
    if p.l > 0:
        return q, p


def passage(rows, contacts, home):
    # A resolved arrival and exactly one outgoing piece at the same home.
    touched = rows[1, 3:6]
    if np.count_nonzero(touched) != 1 or touched.max() != U:
        return
    i = int(touched.argmax())
    r = rows[:, 6:-18].reshape(2, 3, 26)
    pieces = r[1, :, 0]
    active = np.flatnonzero(pieces)
    if len(active) != 2 or i not in active or (pieces[active] != U).any():
        return
    j = int(active.sum()) - i
    result = crossing(
        r[0, i],
        r[1, i],
        r[1, j],
        1 if contacts[i] > home else -1,
        1 if contacts[j] > home else -1,
    )
    if result is not None:
        q, p = result
        return i, j, q, p


def turn(rows, contacts, home):
    # Three consecutive arrivals at this home, one from each direction.
    turns = [passage(rows[s : s + 2], contacts, home) for s in range(3)]
    if None in turns:
        return
    order, exits, charges, momenta = zip(*turns)
    if len(set(order)) != 3 or exits != order[1:] + order[:1]:
        return
    require(len(set(charges)) == 1, "charge through all three")
    return dict(
        home=home,
        order=[contacts[i] for i in order],
        q=charges[0],
        marks=rows[:, 0].tolist(),
        momentum=[p.values() for p in momenta],
        impulse=lower_bound(momenta),
    )


def rebounds(rows, contacts, home, hits):
    """First immediate return through each pair, in either starting direction."""
    pairs = {}
    means = []
    for k in np.flatnonzero(hits[1:-1] & hits[2:]):
        first = passage(rows[k : k + 2], contacts, home)
        second = passage(rows[k + 1 : k + 3], contacts, home)
        if first is None or second is None:
            continue
        i, j, q, p = first
        if second[:2] != (j, i):
            continue
        require(second[2] == q, "charge on return")
        key = tuple(sorted([i, j]))
        if key in pairs:
            continue
        other = second[3]
        pairs[key] = dict(
            order=[contacts[i], contacts[j]],
            q=q,
            marks=rows[k + 1 : k + 3, 0].tolist(),
            momentum=[p.values(), other.values()],
        )
        means.append((p + other) / 2)
        if len(pairs) == 3:
            return dict(
                home=home,
                pairs=list(pairs.values()),
                outside_impulse=lower_bound(means),
            )


def read(info, tape, name, arm):
    trips, returns = [], []
    for home, contacts in enumerate(info["neighbors"]):
        lab = tape["lab"][:, home]
        unit = int(lab[:, OTHER].max() - lab[:, OPEN].max())
        rows = lab[:, -WIDTH:].astype(np.int64)
        rows = rows[rows[:, 0] > 0]
        rows = rows[np.argsort(rows[:, 0])]
        if len(rows) < 4:
            continue
        require(unit > 0 and (np.diff(rows[:, 0]) == unit).all(), "clock")
        hits = np.any(rows[:, 3:6], axis=1)
        pairings = rebounds(rows, contacts, home, hits)
        if pairings:
            returns.append(pairings)
        for k in np.flatnonzero(hits[1:-2] & hits[2:-1] & hits[3:]):
            result = turn(rows[k : k + 4], contacts, home)
            if result:
                trips.append(result)
    return dict(trips=trips, returns=returns), {}


if __name__ == "__main__":
    root = Path(sys.argv[1])
    for panel in sys.argv[2:] or PANELS:
        data = {}
        for name, key, spec, a, b in delivered(
            root / panel, LAW, settings(panel), read
        ):
            data[name + key] = a
            print(name, key, len(a["trips"]), len(a["returns"]), flush=True)
        (root / panel / "junctions.json").write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
