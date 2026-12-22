"""Earlier Compass delivery. Freeze six sources before the complete count."""

import json
import sys

import numpy as np

from .. import dimension, hill, last, mixed, order
from . import read


def data():
    info, labels, words, signs = read.unpack()
    return info, dict(labels=labels, words=words, sign=signs)


def select():
    info, packet = data()
    events, rel = mixed.panel(info, packet, "contacts")
    used, best, idx = hill.maximize(rel, 100, False, 63)
    return dict(
        first75=len(events),
        used=used,
        best=best,
        ids=idx.tolist(),
        anchors=[events[i] for i in idx],
    )


def report():
    info, packet = data()
    chosen = json.loads((read.HERE / "selection.json").read_bytes())
    anchors = list(map(tuple, chosen["anchors"]))
    chart = order.earliest(info, packet["labels"])
    closes, meets = last.coverage(chart, packet, anchors)
    sign = packet["sign"]
    early = np.where(sign[:75] != 0, closes[:75], 64)
    tests = {}
    extra = {}
    for v in range(64):
        sharp = np.argwhere(early == v)
        any_close = np.argwhere(closes == v)
        any_meet = np.argwhere(meets == v)
        if len(sharp):
            t, h = map(int, sharp[0])
            tests[v] = (t + 1, h)
        elif len(any_close):
            t, h = map(int, any_close[0])
            extra[v] = (t + 1, h)
        elif len(any_meet):
            t, e = map(int, any_meet[0])
            h, b = chart[0][e]
            (k,) = np.flatnonzero(packet["labels"][t, h] == b)
            extra[v] = (t + 1, int(h), int(k))
    if len(tests) != chosen["best"] or not all(sign[t - 1, h] for t, h in anchors):
        raise ValueError("different panel")
    queries = {**tests, **extra}
    q = [queries[k] for k in sorted(queries)]
    rel = last.check(packet, anchors, q)
    np.testing.assert_array_equal(
        (rel | rel.T)[:6, 6:].T @ (1 << np.arange(6)), sorted(queries)
    )
    return dict(
        **chosen,
        queries=tests,
        additional=extra,
        missing=sorted(set(range(64)) - set(queries)),
        sharp75=last.describe(early)[:64],
        sharp=last.describe(closes[sign != 0])[:64],
        closes=last.describe(closes)[:64],
        contacts=last.describe(meets)[:64],
        directed=int(rel.sum()),
        future=[np.flatnonzero(row).tolist() for row in rel],
    )


def embed():
    claim = json.loads((read.HERE / "last.json").read_bytes())
    if not claim["missing"]:
        raise ValueError("all patterns present")
    p = claim["anchors"] + list(claim["queries"].values())
    graph = np.zeros((len(p), len(p)), bool)
    for i, row in enumerate(claim["future"]):
        graph[i, row] = True
    return dimension.embed(graph, p)


if __name__ == "__main__":
    print(
        json.dumps(
            {"selection": select, "last": report, "chart": embed}[sys.argv[1]](),
            indent=1,
        )
    )
