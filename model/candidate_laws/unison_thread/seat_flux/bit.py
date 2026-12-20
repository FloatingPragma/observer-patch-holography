"""One local sign and the restrictions imposed by every reported order."""

import json
import numpy as np

from . import order, packet

ANCHOR = 631
OFFSET = ANCHOR - packet.FIRST


def possible(row, ranks, pair):
    """Check the time slice at arbitrary real scores. Vertex zero ties all unchanged edges."""
    active = {}
    touched = set(pair)
    for i in pair:
        for j in row[i].tolist():
            touched.add(j)
            key = (min(i, j), max(i, j))
            if key not in active:
                active[key] = len(active) + 1
    weak = [1 << i for i in range(len(active) + 1)]
    strict = []
    for i in touched:
        a = row[i].tolist()
        ids = [active.get((min(i, j), max(i, j)), 0) for j in a]
        for j in (0, 1):
            x, y = ids[j : j + 2]
            weak[x] |= 1 << y
            if ranks[a[j]] < ranks[a[j + 1]]:
                strict.append((x, y))
    # A return path across a strict step is impossible. Zero and an
    # active edge in one strongly connected component force a tie.
    for i, s in enumerate(weak):
        for j, r in enumerate(weak):
            if r & (1 << i):
                weak[j] |= s
    valid = not any(weak[y] & (1 << x) for x, y in strict)
    no_tie = not any(
        (weak[0] & (1 << i)) and (weak[i] & 1) for i in range(1, len(weak))
    )
    return valid, valid and no_tie


def alternatives(ranks, peers):
    layers = [[], [], []]
    for row in peers:
        inv = order.hits(ranks, row)
        options = order.covers(len(row), inv)
        buckets = [set(), set(), set()]
        for a, b in options:
            for bucket, ok in zip(
                buckets, (True, *possible(row, ranks, (a, b))), strict=True
            ):
                if ok:
                    bucket.update(((a, b), (b, a)))
        for layer, bucket in zip(layers, buckets, strict=True):
            layer.append(bucket)
    return layers


def orient(layer, peers, sign):
    if sign not in (-1, 1):
        raise ValueError("sign")
    informed = layer.copy()
    informed[OFFSET] = {v for v in layer[OFFSET] if v[0 if sign == 1 else 1] == order.H}
    forward, both = order.filter_paths(informed, peers, None)
    return forward, both


def ranges(rows, condition):
    values = [i + packet.FIRST for i, r in enumerate(rows) if condition(r)]
    ends = []
    for i in values:
        if ends and ends[-1][1] == i - 1:
            ends[-1][1] = i
        else:
            ends.append([i, i])
    return ends


def stage_summary(rows):
    return dict(
        **order.summarize(rows),
        symmetric_ranges=ranges(rows, lambda r: all((m, p) in r for p, m in r)),
    )


def stack(layer, peers, local, sign):
    _, unsigned = order.filter_paths(layer, peers, None)
    early, late = orient(layer, peers, sign)
    known = []
    for candidates, w in zip(layer, local, strict=True):
        q = int(w[-1]) // 3 % 3 - 1
        known.append(
            {(p, m) for p, m in candidates if (p == order.H) - (m == order.H) == q}
        )
    _, all_local = order.filter_paths(known, peers, local)
    return dict(
        cover=layer, order=unsigned, forward=early, bit=late, all_words=all_local
    )


def report():
    info, _ = packet.archive.inputs(packet.KEY)
    first, last = packet.FIRST, packet.LAST
    local, words, peers, _ = packet.old.load()
    y = packet.delivery()
    peers = peers[first:last]
    local = local["word"][first - 1 : last - 1]
    ranks = np.asarray(info["ballots"])
    sign = int(local[OFFSET, -1]) // 3 % 3 - 1
    witness = order.hits(ranks, peers[-1])
    if not witness:
        raise ValueError("no final inversion")
    result = dict(orientation=sign, last_witness=sorted(witness[0]))
    for name, layer in zip(
        ("inversion", "allow_tie", "no_tie"), alternatives(ranks, peers), strict=True
    ):
        branches = stack(layer, peers, local, sign)
        panel = {k: stage_summary(r) for k, r in branches.items()}
        panel["at_631"] = sorted(layer[OFFSET])
        panel["bit_meter"] = order.evaluate(branches["bit"], y, info)
        panel["forward_meter"] = order.evaluate(branches["forward"], y, info)
        result[name] = panel
        q = (words[first - 1 : last - 1, :, -1] // 3 % 3).astype(int) - 1
        for t, row in enumerate(q):
            (p,) = np.flatnonzero(row == 1)
            (m,) = np.flatnonzero(row == -1)
            for k, sets in branches.items():
                if (p, m) not in sets[t]:
                    raise ValueError((t + first, name, k))
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
