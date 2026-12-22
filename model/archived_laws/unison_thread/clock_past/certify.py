"""Independent check of all tested close pairs from reciprocal contact slots.

No scheduler, optimizer, stored future list or central bounds feed the order.
The graph includes unchanged appointments. An event (t,h) is the close after
three slots. A separate (t,h,j) identifies the actual contact at slot j.
"""

from hashlib import sha256
from itertools import permutations
import json
from math import comb
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
A = 397
ANCHORS = 5


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def mates(labels, words, signs):
    """Match each local slot directly to its unique reverse address."""
    m, n, k = labels.shape
    check(k == 3 and labels.shape == words.shape and signs.shape == (m, n), "shape")
    check(0 <= labels.min() and labels.max() < n, "address")
    rows = np.arange(m)[:, None, None]
    sites = np.arange(n)[None, :, None]
    check(not (labels == sites).any(), "self contact")
    check(
        (np.sort(labels, axis=2) == np.sort(labels[:1], axis=2)).all(),
        "changed neighbors",
    )
    reverse = labels.astype(np.int32) * 3
    seen = np.zeros(labels.shape, dtype=np.int8)
    for slot in range(3):
        hit = labels[rows, labels, slot] == sites
        seen += hit
        reverse += slot * hit
    check((seen == 1).all(), "nonreciprocal slots")
    check(0 <= words.min() and words.max() <= 80, "word")
    old, other, new, peer = (words // r % 3 for r in (27, 9, 3, 1))
    check((old + other == new + peer).all(), "stock")
    check((np.maximum(new, peer) - np.minimum(new, peer) <= 1).all(), "unbalanced pair")
    check((old[:, :, 1:] == new[:, :, :-1]).all(), "within-write continuity")
    check((old[1:, :, 0] == new[:-1, :, 2]).all(), "across-write continuity")
    twin = np.take_along_axis(words.reshape(m, -1), reverse.reshape(m, -1), axis=1)
    check(
        (twin.reshape(words.shape) == 27 * other + 9 * old + 3 * peer + new).all(),
        "word reversal",
    )
    mask = (old != new).any(axis=2) & (new[:, :, 2] == 1)
    check(
        np.isin(signs, [-1, 0, 1]).all() and (mask == (signs != 0)).all(), "hand mask"
    )
    return reverse


def packet():
    src = json.loads((HERE / "order_source.json").read_text())
    manifest = HERE.parent / "one_write" / "large.json"
    check(src["file"] == digest(HERE / "order.npz"), "changed archive")
    check(
        src["source"] == digest(manifest)
        and src["plan"] == digest(HERE / "ORDER_PLAN.md"),
        "provenance",
    )
    run = json.loads(manifest.read_text())["cases"]["L3-1643001"]
    check({s["receiver"] for s in src["seals"]} == {A, 440}, "receivers")
    check(
        len({s["active_sha256"] for s in src["seals"] + run["seals"]}) == 1,
        "active tape",
    )
    with np.load(HERE / "order.npz", allow_pickle=False) as f:
        labels, words, signs = f["labels"], f["words"], f["sign"]
    check(labels.shape == (run["writes"], 1280, 3), "duration")
    close = words[:, :, 2] // 3 % 3
    mixed = (close.min(1) == 0) & (close.max(1) == 2)
    check(not mixed[-1] and mixed[:-1].all(), "stopping write")
    check(np.count_nonzero(words == 22) == run["strict"], "strict repair count")
    return src, mates(labels, words, signs), words, signs


def previous(row, ends, contacts, rows):
    """Depth-first evaluation of the successor graph of one write.

    Slot address 3*h+j has two outgoing edges, one to each participant's
    next slot or close. Cache the same result at both ends. The recursion
    follows appointment identities, without sorting into parallel layers.
    """
    cache = [None] * len(row)

    def visit(i):
        if cache[i] is not None:
            check(cache[i] != -1, "contact cycle")
            return cache[i]
        j = row[i]
        cache[i] = cache[j] = -1
        x = visit(i + 1) if i % 3 != 2 else ends[i // 3]
        y = visit(j + 1) if j % 3 != 2 else ends[j // 3]
        bits = x | y
        if contacts and i in contacts:
            k = contacts[i]  # the two ends are the same appointment
            rows[k] = bits
            bits |= 1 << k
        cache[i] = cache[j] = bits
        return cache[i]

    return [visit(i) for i in range(0, len(row), 3)]


def successors(reverse, events):
    """Use arbitrary-size integer sets, so every query and close is distinct."""
    m, n, _ = reverse.shape
    selected = [[] for _ in range(m)]
    check(len(set(events)) == len(events), "duplicate close")
    contacts = [{} for _ in range(m)]
    for i, (t, h, *slot) in enumerate(events):
        check(1 <= t <= m and 0 <= h < n, "event outside receipt")
        if slot:
            check(len(slot) == 1 and 0 <= slot[0] < 3, "bad slot")
            j = int(reverse[t - 1, h, slot[0]])
            check(j not in contacts[t - 1], "duplicate contact")
            contacts[t - 1][3 * h + slot[0]] = contacts[t - 1][j] = i
        else:
            selected[t - 1].append((h, i))
    rows, ends = [None] * len(events), [0] * n
    for t in reversed(range(m)):
        for h, i in selected[t]:
            rows[i] = ends[h]  # strict future excludes this event
            ends[h] |= 1 << i
        ends = previous(reverse[t].ravel().tolist(), ends, contacts[t], rows)
    return {e: (1 << i, rows[i]) for i, e in enumerate(events)}


def vacancy(reverse, words):
    """Follow the uninterrupted vacancy starting at 397's close 53."""
    h, path = A, []
    for t in (54, 55):
        j = 0
        while j < 3:
            w = int(words[t - 1, h, j])
            if w == 12:  # 01 -> 10, while the other contact end reads 28
                dest, slot = divmod(int(reverse[t - 1, h, j]), 3)
                path.append([t, h, dest, j, slot, w, int(words[t - 1, dest, slot])])
                h, j = dest, slot
            else:
                check(w in (0, 10), "vacancy lost")
            j += 1
    check(h == A and len(path) == 8 and path[-1][0] == 55, "missing return")
    return path


def anchors(coords):
    """Determinant of the five (1,t,x,y,z) rows, by exact expansion."""
    a = [[1, *row] for row in coords[:ANCHORS]]
    total = 0
    for perm in permutations(range(ANCHORS)):
        term = 1
        for i, col in enumerate(perm):
            term *= a[i][col] * (-1) ** sum(col < v for v in perm[:i])
        total += term
    return total


def verify_pairs(events, coords, graph):
    """Compare one strict integer interval with both graph directions."""
    check(len(coords) == len(events) == len(set(events)), "positions")
    check(
        all(len(r) == 4 and all(type(x) is int for x in r) for r in coords),
        "integer chart",
    )
    vertices = [graph[e] for e in events]
    counts, margin = [0, 0], [None, None]
    for i, (t, x, y, z) in enumerate(coords):
        bit, after = vertices[i]
        for j in range(i):
            other, future = vertices[j]
            u, a, b, c = coords[j]
            delta = (t - u) ** 2 - (x - a) ** 2 - (y - b) ** 2 - (z - c) ** 2
            causal = delta > 0
            if (
                delta == 0
                or bool(other & after) != (causal and t < u)
                or bool(bit & future) != (causal and t > u)
            ):
                raise ValueError(f"interval mismatch at {events[i]}, {events[j]}")
            counts[causal] += 1
            if margin[causal] is None or abs(delta) < margin[causal]:
                margin[causal] = abs(delta)
    return dict(
        events=len(events),
        pairs=sum(counts),
        directed=counts[1],
        incomparable=counts[0],
        timelike_min=margin[1],
        spacelike_min=margin[0],
    )


def future(graph, e, pool):
    return [i for i, v in enumerate(pool) if graph[e][1] & graph[v][0]]


def boundaries(graph, e, clock):
    before = [t for t, u in enumerate(clock, 1) if graph[u][1] & graph[e][0]]
    after = [t for t, u in enumerate(clock, 1) if graph[e][1] & graph[u][0]]
    return [max(before, default=0), min(after, default=len(clock) + 1)]


def patterns(events, graph):
    a = events[:ANCHORS]
    masks = []
    for e in events[ANCHORS:]:
        bit, after = graph[e]
        masks.append(
            sum(
                1 << j
                for j, v in enumerate(a)
                if after & graph[v][0] or bit & graph[v][1]
            )
        )
    check(sorted(masks) == list(range(1 << ANCHORS)), "missing comparability pattern")
    return masks


def report():
    src, reverse, words, signs = packet()
    names = ["dimension", "main", "trip", "wide", "route"]
    files = {k: HERE / (k + ".json") for k in names}
    claims = {k: json.loads(v.read_text()) for k, v in files.items()}
    points = {k: [tuple(e[:2]) for e in doc["events"]] for k, doc in claims.items()}
    base = points["dimension"]
    check(
        all(type(v) is int for seq in points.values() for e in seq for v in e),
        "close address",
    )
    check(all(t == base[0][0] for t, _ in base[:ANCHORS]), "source label")
    clock = [(t, A) for t in range(1, len(signs) + 1)]
    path = vacancy(reverse, words)
    trip = [(t, dest) for t, _, dest, *_ in path]
    swaps = [(t, h, slot) for t, h, _, slot, *_ in path]
    check(points["main"] == base and points["trip"] == base + trip[:-1], "extension")
    t = base[0][0]
    band = {(t, h) for h, s in enumerate(signs[t - 1]) if s}
    check(
        points["wide"][: len(base)] == base and set(points["wide"]) == set(base) | band,
        "wide extension",
    )
    check(points["route"] == points["wide"] + trip[:-1], "wrong route closes")
    check(claims["route"]["contacts"] == path, "wrong contact evidence")
    points["route"].extend(swaps)
    selected = sorted(set(clock).union(*points.values()))
    graph = successors(reverse, selected)
    chain = [(53, A), *swaps, (55, A)]
    for i, event in enumerate(chain):
        check(
            future(graph, event, chain) == list(range(i + 1, len(chain))),
            "broken route",
        )
    dim = claims["dimension"]
    for t, h, s in dim["events"]:
        check(s != 0 and s == signs[t - 1, h], "hand reading")
    masks = patterns(base, graph)
    check(dim["future"] == [future(graph, e, base) for e in base], "future lists")
    results = {}
    for name, doc in claims.items():
        local = points[name]
        if name == "dimension":
            coords, events = doc["chart"]["tx_yz"], local
            gap = doc["chart"]["min_squared_margin"]
        else:
            grid = doc["grid"]
            check(doc["observer"] == A and type(grid) is int and grid > 0, "clock")
            check(
                [boundaries(graph, e, clock) for e in local] == doc["bounds"],
                "clock bounds",
            )
            if name == "route":
                wide = claims["wide"]
                fixed = wide["solution"]["coordinates"]
                rows = doc["coordinates"]
                check(
                    grid == wide["grid"] and rows[: len(fixed)] == fixed,
                    "changed wide chart",
                )
                check(
                    rows[-len(swaps)][1:] == rows[-1][1:] == [0, 0, 0],
                    "off-axis endpoints",
                )
                gap = doc["diagnostics"]["minimum"]
            else:
                rows = doc["solution"]["coordinates"]
                gap = doc["solution"]["minimum"]
            coords = rows + [[grid * t, 0, 0, 0] for t, _ in clock]
            events = local + clock
            check(len(events) == doc["total"], "event count")
        stats = verify_pairs(events, coords, graph)
        check(stats["pairs"] == doc["pairs"] == comb(len(events), 2), "pair count")
        check(min(stats["timelike_min"], stats["spacelike_min"]) == gap, "margin")
        if name == "dimension":
            check(stats["directed"] == dim["comparable"], "comparable count")
        determinant = anchors(coords)
        check(determinant != 0, "affine dependence")
        results[name] = dict(
            **stats,
            anchor_determinant=determinant,
            contact_events=sum(len(e) == 3 for e in events),
            hand_events=sum(
                int(signs[t - 1, h] != 0) for t, h, *slot in events if not slot
            ),
            certificate_sha256=digest(files[name]),
        )
    return dict(
        order_sha256=src["file"],
        active_sha256=src["seals"][0]["active_sha256"],
        contacts=int(words.size // 2),
        strict_repairs=int(np.count_nonzero(words == 22)),
        centre_hands=int(np.count_nonzero(signs[:, A])),
        anchors=base[:ANCHORS],
        patterns=masks,
        vacancy_arrivals=trip,
        slot_bounds=[boundaries(graph, e, clock) for e in swaps],
        axis_events=[claims["route"]["coordinates"][i] for i in (-len(swaps), -1)],
        verified=results,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
