"""Select the exhaustive settings using only the first contact record."""

from itertools import product
import json
import numpy as np

from ...chime import sphere
from . import packet, settle as s

PAIRS, PATTERN, _ = s.prepare.design()
NEIGHBORS = sphere.adjacency(sphere.sphere(1))
ADDRESS = {tuple(sorted(x)): k for k, x in enumerate(PAIRS.tolist())}


def rank(home, other):
    return ADDRESS[tuple(sorted((home, other)))]


def isolation(ballot):
    # Give each departure access to every neighbor, even if that
    # departure actually comes too late. Neutral contacts retain their
    # common ballot order. Check before using a closing meter.
    pairs = [(a, b) for a, b in PAIRS if a not in s.HOMES and b not in s.HOMES]
    pairs.sort(
        key=lambda e: sorted([int(ballot[i]) for i in e], reverse=True), reverse=True
    )
    for h, t in (s.HOMES, s.HOMES[::-1]):
        sites = set(NEIGHBORS[h])
        for a, b in pairs:
            if a in sites or b in sites:
                sites.update((a, b))
        if sites.intersection(NEIGHBORS[t]):
            return False
    return True


def directions(row):
    if not isolation(row["ballot"]):
        raise ValueError("possible interference")
    words = row["words"].astype(int)
    np.testing.assert_array_equal(words[:, 0] // 27, row["initial"])
    state = words[:, -1] // 3 % 3 - 1
    if set(np.flatnonzero(state)) != set(s.HOMES) or state.sum() != 0:
        raise ValueError("other probes")
    table = []
    for h, inside in zip(s.HOMES, s.INSIDE, strict=True):
        values = {
            k: state[h] * (1 if h < k else -1) * row["close"][rank(h, k)]
            for k in NEIGHBORS[h]
        }
        if len(set(values.values())) != 3 or not all(
            np.isfinite(list(values.values()))
        ):
            raise ValueError("ambiguous rank")
        order = sorted(values, key=values.get, reverse=True)
        table.append(dict(order=order, entry=(4, 2, 1)[order.index(inside)]))
    return table


def contrast(rows):
    a, b, c, d = [[r["entry"] for r in rows[arm]] for arm in s.ARMS]
    if a[0] != b[0] or c[0] != d[0] or a[1] != c[1] or b[1] != d[1]:
        raise ValueError("remote change in rank")
    return (a[0] - c[0]) * (a[1] - b[1])


def report():
    data = packet.read("free")
    all_rows = {k: directions(row) for k, row in data.items()}
    selection = {}
    stats = {}
    for q in (1, -1):
        values = {}
        for seed in s.SEEDS:
            rows = {arm: all_rows[f"{seed}_{q}_{arm}"] for arm in s.ARMS}
            values[seed] = contrast(rows)
            if values[seed] > 0:
                raise ValueError("wrong contrast sign")
        winner = min(values, key=values.get)
        selection[str(q)] = winner if values[winner] < 0 else None
        stats[str(q)] = {str(seed): v for seed, v in values.items()}
    return dict(
        source=s.digest(packet.VIEW / "free" / "before.npz"),
        selected=selection,
        numerator=stats,
        rows=all_rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
