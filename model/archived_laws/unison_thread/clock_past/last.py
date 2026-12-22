"""Test the 64th comparison against every active close and appointment."""

import json
import numpy as np

from . import order, certify, mixed, dimension

ANCHORS = [(7, 199), (12, 950), (9, 437), (13, 737), (11, 671), (16, 592)]


def coverage(chart, packet, anchors):
    edges, layers = chart
    m, n = packet["sign"].shape
    closes = np.zeros((m, n), np.uint8)
    meets = np.zeros((m, len(edges)), np.uint8)
    for reverse in [False, True]:
        state = np.zeros(n, np.uint8)
        for t in reversed(range(m)) if reverse else range(m):

            def add():
                for i, (s, h) in enumerate(anchors):
                    if t + 1 == s:
                        state[h] |= 1 << i
                closes[t] |= state

            if reverse:
                add()
            for group in reversed(layers[t]) if reverse else layers[t]:
                i, j = edges[group].T
                state[i] = state[j] = state[i] | state[j]
                meets[t, group] |= state[i]
            if not reverse:
                add()
    for s, h in anchors:
        closes[s - 1, h] = 64
    return closes, meets


def describe(arr):
    return np.bincount(arr.ravel(), minlength=65).tolist()


def select(chart, packet, anchors):
    closes, meets = coverage(chart, packet, anchors)
    sign = packet["sign"]
    source = np.where(sign[: mixed.LIMIT] != 0, closes[: mixed.LIMIT], 64)
    tests = {}
    for v in range(64):
        when = np.flatnonzero(source == v)
        if len(when):
            t, h = divmod(int(when[0]), source.shape[1])
            tests[v] = (t + 1, h)
    extra = np.argwhere(closes == 25)
    contacts = np.argwhere(meets == 25)
    evidence = []
    if len(extra):
        t, h = map(int, extra[0])
        evidence.append((t + 1, h))
    if len(contacts):
        t, e = map(int, contacts[0])
        i, j = chart[0][e]
        (k,) = np.flatnonzero(packet["labels"][t, i] == j)
        evidence.append((t + 1, int(i), int(k)))
    return dict(
        sharp75=describe(source)[:64],
        sharp=describe(closes[sign != 0])[:64],
        closes=describe(closes)[:64],
        contacts=describe(meets)[:64],
        extra=evidence,
    ), tests


def check(packet, anchors, events):
    reverse = certify.mates(packet["labels"], packet["words"], packet["sign"])
    points = anchors + events
    graph = certify.successors(reverse, points)
    rel = np.zeros((len(points), len(points)), bool)
    for i, e in enumerate(points):
        rel[i, certify.future(graph, e, points)] = True
    return rel


def report():
    info, packet, _ = order.packet()
    chart = order.earliest(info, packet["labels"])
    doc, tests = select(chart, packet, ANCHORS)
    if set(tests) != set(range(64)) - {25}:
        raise ValueError("different panel")
    for s, h in [*ANCHORS, *tests.values()]:
        if not packet["sign"][s - 1, h]:
            raise ValueError("missing sign")
    extra = doc["extra"]
    if extra:
        tests[25] = extra[0]
    test = [tests[k] for k in sorted(tests)]
    rel = check(packet, ANCHORS, test)
    actual = (rel | rel.T)[:6, 6:].T @ (1 << np.arange(6))
    np.testing.assert_array_equal(actual, sorted(tests))
    if extra:
        dimension.validate(rel, 6)
    return dict(
        **doc,
        anchors=ANCHORS,
        queries=tests,
        directed=int(rel.sum()),
        future=[np.flatnonzero(row).tolist() for row in rel],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
