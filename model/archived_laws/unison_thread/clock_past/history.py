"""Audit the full 397 and 440 comparison and the first 53 causal orders.

Events in the order certificates are [home, active close]. Each observed
contact joins both endpoint lines at their recorded slots. Reachability
allows both outputs to carry both pasts even if the actual load did not move.
Every peer's earlier close already reaches the current close this way,
so adding previous-version edges between closes leaves this order unchanged.

Nonreach is absence of an ordered sequence of these contacts. A realization
reflecting as well as preserving this order must exclude extra causal pairs
between the represented events. A model preserving only observed influences
can allow unobserved causal connections. Neither test reconstructs every
dependency of the field calculation, priorities or global stopping decision.
"""

from collections import Counter, deque
import json
from pathlib import Path
import sys

import numpy as np

from . import pack
from ..one_write import ordinary, read
from ...chime import sphere

A, B, C = 397, 440, 1206
LIMIT = 53
HERE = Path(__file__).parent


def delivered(root):
    path = root / "manifest.json"
    meta = json.loads((HERE / "source.json").read_bytes())
    if (
        pack.digest(path) != meta["manifest"]
        or path.read_bytes() != (pack.settle.ORIGINAL / "large.json").read_bytes()
    ):
        raise ValueError("wrong manifest")
    key = pack.settle.KEY
    case = json.loads(path.read_bytes())["cases"][key]
    if case["files"] != meta["history"]:
        raise ValueError("different files")
    sample = ordinary.load(root, key, case)
    info, tape, y, sa = read.delivered(sample, A)
    other, meter, z, sb = read.delivered(sample, B)
    if (
        [sa, sb] != meta["receivers"]
        or info != other
        or sa["active_sha256"] != sb["active_sha256"]
        or sa["active_sha256"] != case["seals"][0]["active_sha256"]
    ):
        raise ValueError("different copies")
    for k in tape:
        np.testing.assert_array_equal(tape[k], meter[k], strict=True)
    np.testing.assert_array_equal(y, z, strict=True)
    words = sphere._codes(info).reshape(len(info["faces"]), -1, 3).transpose(1, 0, 2)
    data = dict(labels=tape["lab"], words=words, sign=y, delta=tape["lo"] - tape["hi"])
    chart, early, _ = pack.load()
    for k in early:
        np.testing.assert_array_equal(data[k][:LIMIT], early[k], strict=True)
    if any(info[k] != v for k, v in chart.items()):
        raise ValueError("different chart")
    if len(y) != 850 or y.shape[1] != 1280 or info["passes"] != 850:
        raise ValueError("different preparation")
    return (
        info,
        data,
        dict(
            manifest=meta["manifest"],
            files=case["files"],
            receivers=[sa, sb],
            records=info["records_sha256"],
        ),
    )


def pairs(info):
    # Rebuild both endpoint addresses from the two occurrences of each
    # undirected screen side. Do not use a service permutation.
    sides = {}
    for home, f in enumerate(info["faces"]):
        for k, v in enumerate(f):
            sides.setdefault(tuple(sorted((v, f[k - 1]))), []).append(home)
    if any(len(p) != 2 for p in sides.values()):
        raise ValueError("open chart")
    return np.array([sides[e] for e in sorted(sides)])


def peel(pair, left, right, reverse):
    """All ready contacts form an antichain. A round removes one level."""
    a, b = pair.T
    slot = np.full(2 * len(pair) // 3, 2 if reverse else 0)
    stop = -1 if reverse else 3
    rounds = []
    while (slot != stop).any():
        edges = np.flatnonzero((slot[a] == left) & (slot[b] == right))
        if not len(edges):
            raise ValueError("cyclic appointments")
        slot[pair[edges].ravel()] += -1 if reverse else 1
        rounds.append(edges)
    return rounds[::-1] if reverse else rounds


def verify(info, data):
    lab, words, sign, delta = (data[k] for k in ("labels", "words", "sign", "delta"))
    graph = np.asarray(info["neighbors"])
    pair = pairs(info)
    n = graph.shape[0]
    tlen = len(lab)
    if (
        sorted(info["ballots"]) != list(range(n))
        or sphere.adjacency(info["faces"]) != info["neighbors"]
    ):
        raise ValueError("wrong chart or ballots")
    if not np.all(np.sort(lab, axis=2) == np.sort(graph, axis=1)):
        raise ValueError("wrong neighbours")
    a, b = pair.T
    if (
        delta.shape != (tlen, len(a))
        or (delta == 0).any()
        or not np.isfinite(delta).all()
    ):
        raise ValueError("invalid offers")
    pos = (lab[:, a] == b[:, None]).argmax(2)
    rev = (lab[:, b] == a[:, None]).argmax(2)
    ts = np.arange(tlen)[:, None]
    lower = words[ts, a, pos].astype(int)
    upper = words[ts, b, rev].astype(int)
    pre, other, post, theirs = (lower // k % 3 for k in (27, 9, 3, 1))
    if np.any(lower >= 81) or not np.array_equal(
        upper, 27 * other + 9 * pre + 3 * theirs + post
    ):
        raise ValueError("mismatched words")
    total = pre + other
    if not np.array_equal(
        post, total // 2 + (total % 2) * (delta > 0)
    ) or not np.array_equal(theirs, total - post):
        raise ValueError("wrong split or offer direction")
    opening = words[:, :, 0] // 27
    closing = words[:, :, -1] // 3 % 3
    if not np.array_equal(opening[1:], closing[:-1]) or not np.array_equal(
        words[:, :, 1:] // 27, words[:, :, :-1] // 3 % 3
    ):
        raise ValueError("broken load continuity")
    if "initial_loads" in info and (
        opening[0].tolist() != info["initial_loads"]
        or closing[-1].tolist() != info["final_loads"]
    ):
        raise ValueError("wrong endpoints")
    changed = np.any(words // 27 != words // 3 % 3, axis=2)
    if not np.array_equal(abs(sign), changed & (closing == 1)):
        raise ValueError("incorrect read mask")

    # Compare legal forward executions of the local words in both orders.
    # The longest chain recurrence gives a separate proof of minimal depth.
    heights = []
    orders = []
    critical = []
    same = []
    for t in range(tlen):
        early = peel(pair, pos[t], rev[t], False)
        late = peel(pair, pos[t], rev[t], True)
        if len(early) != len(late):
            raise ValueError("inconsistent height")
        heights.append(len(early))
        for groups in (early, late):
            loads = opening[t].astype(int)
            depth = np.zeros(n, int)
            for row in groups:
                i, j = pair[row].T
                if not (
                    np.array_equal(loads[i], pre[t, row])
                    and np.array_equal(loads[j], other[t, row])
                ):
                    raise ValueError("wrong earlier slots")
                loads[i], loads[j] = post[t, row], theirs[t, row]
                depth[i] = depth[j] = 1 + np.maximum(depth[i], depth[j])
            if depth.max() != len(groups) or not np.array_equal(loads, closing[t]):
                raise ValueError("wrong depth or closing loads")
        if len(early) > len(critical):
            # Select any single longest chain in the actual appointment order.
            edge = early[-1][0]
            path = [int(edge)]
            for layer in early[-2::-1]:
                edge = next(e for e in layer if set(pair[e]).intersection(pair[edge]))
                path.append(int(edge))
            critical = pair[path[::-1]].tolist()
        if all(np.array_equal(x, y) for x, y in zip(early, late, strict=True)):
            same.append(t + 1)
        if t < LIMIT:
            orders.append((early, late))
    counts = abs(sign).sum(axis=1).tolist()
    return dict(
        writes=tlen,
        pairs=len(a) * tlen,
        endpoint_words=words.size,
        signs=int(sum(counts)),
        positive=int((sign > 0).sum()),
        heights=heights,
        sign_counts=counts,
        max_height=max(heights),
        max_writes=[i + 1 for i, d in enumerate(heights) if d == max(heights)],
        height_histogram={str(k): v for k, v in sorted(Counter(heights).items())},
        sum_separate_heights=sum(heights),
        first_max_chain=critical,
        identical_early_late=same,
    ), orders


def distance(graph, start):
    d = np.full(len(graph), -1)
    d[start] = 0
    q = deque([start])
    while q:
        h = q.popleft()
        for j in graph[h]:
            if d[j] < 0:
                d[j] = d[h] + 1
                q.append(j)
    if np.any(d < 0):
        raise ValueError("disconnected")
    return d


def frontier(orders, graph, pair, home, forward, extra=False):
    """Latest reachable previous source or earliest reachable future target.

    Retaining the source's last label is lossless by the self chain.
    Strengthened control gives every neighbour's previous close to the
    opening before any slot, rather than to the subsequent close.
    """
    n = len(graph)
    end = len(orders) + 1
    x = np.full(n, -1 if forward else end)
    out = np.empty((end, n), int)
    steps = range(end) if forward else range(end - 1, -1, -1)
    combine = np.maximum if forward else np.minimum
    for t in steps:
        if t != steps.start:
            if forward and extra:
                x = combine(x, combine.reduce(x[graph], axis=1))
            for row in orders[t - 1] if forward else reversed(orders[t]):
                i, j = pair[row].T
                x[i] = x[j] = combine(x[i], x[j])
            if not forward and extra:
                x = combine(x, combine.reduce(x[graph], axis=1))
        x[home] = t
        out[t] = x
    return out


def legs(graph, labs, start, count):
    """Check every one-write peer step in both recorded partner lists."""
    d = distance(graph, B)
    path = [A]
    while path[-1] != B:
        h = path[-1]
        path.append(int(min(j for j in graph[h] if d[j] == d[h] - 1)))
    if len(path) != 5:
        raise ValueError("unexpected A-B distance")
    full = [[A, start]]
    for leg in range(count):
        route = path if leg % 2 == 0 else path[::-1]
        for i, j in zip(route, route[1:]):
            t = full[-1][1]
            if full[-1][0] != i or j not in labs[t, i] or i not in labs[t, j]:
                raise ValueError("missing leg")
            full.append([j, t + 1])
    return full


def comparison(info, data, orders):
    graph = np.asarray(info["neighbors"])
    pair = pairs(info)
    dA, dB = distance(graph, A), distance(graph, B)
    traces = {}
    for extra in (False, True):
        for home in (A, B):
            for fw in (False, True):
                x, y = (
                    frontier(order, graph, pair, home, fw, extra)
                    for order in zip(*orders, strict=True)
                )
                np.testing.assert_array_equal(x, y)
                traces[home, fw, extra] = x

    def bounds(home, t, extra):
        return [
            int(traces[A, True, extra][t, home]),
            int(traces[A, False, extra][t, home]),
            int(traces[B, False, extra][t, home]),
        ]

    def example(home, w, t, count, extra):
        witness = legs(graph, data["labels"], t, count)
        prior, after, endB = bounds(home, w, extra)
        if not (prior < t < w < t + 4 * count < (endB if count % 2 else after)):
            raise ValueError("witness reaches endpoint")
        if dA[home] <= w - t or (dB if count % 2 else dA)[home] <= t + 4 * count - w:
            raise ValueError("short version path")
        return dict(
            event=[home, w],
            stations=witness[::4],
            chain=witness,
            previous_steps=[int(dA[home]), int(dB[home])],
            union=bounds(home, w, False),
            early_import=bounds(home, w, True),
        )

    counts = {}
    for end, gap in ((A, 20), (B, 20), (A, 24)):
        for extra in (False, True):
            count = []
            for t in range(1, LIMIT + 1 - gap):
                times = slice(t + 1, t + gap)
                possible = (traces[A, True, extra][times] < t) & (
                    traces[end, False, extra][times] > t + gap
                )
                count.append([int(possible[gap // 2 - 1].sum()), int(possible.sum())])
            counts[f"{end}_{gap}_{'early_import' if extra else 'union'}"] = count
    return dict(
        names=["latest_A_ancestor", "earliest_A_descendant", "earliest_B_descendant"],
        outside=[-1, LIMIT + 1],
        witness=example(C, 32, 20, 6, False),
        control=example(1205, 21, 11, 5, True),
        midpoint_and_all=counts,
    )


def resets(data):
    out = []
    labels, words, sign = (data[k] for k in ("labels", "words", "sign"))
    for t in (53, 54):
        h = 394
        if not sign[t - 1, h]:
            raise ValueError("no reset")
        events = []
        for k in range(t, len(labels)):
            s = 0
            while s < 3:
                j = int(labels[k, h, s])
                back = int(np.flatnonzero(labels[k, j] == h).item())
                w = int(words[k, h, s])
                move = (w // 27 + w // 9 % 3) % 2 and w // 27 != w // 3 % 3
                events.append([k + 1, h, j, s, back, w, int(words[k, j, back])])
                if move:
                    h, s = j, back
                s += 1
            if sign[k, h]:
                out.append(
                    dict(
                        reset=[394, t, int(sign[t - 1, 394])],
                        read=[h, k + 1, int(sign[k, h])],
                        contacts=events,
                    )
                )
                break
        else:
            raise ValueError("unread reset")
    return out


def report(root):
    info, data, source = delivered(root)
    check, orders = verify(info, data)
    return dict(
        source=source,
        active=check,
        order=comparison(info, data, orders),
        resets=resets(data),
    )


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), separators=(",", ":")))
