"""Select on the sharp contact order alone. Fit the frozen panels separately."""

import json
import sys
import numpy as np

from .. import mixed, hill, dimension
from .packet import load, HERE


def subset(events, rel, indices):
    masks = (rel | rel.T)[indices].T @ (1 << np.arange(len(indices)))
    masks[indices] = -1
    patterns, first = np.unique(masks, return_index=True)
    if patterns[0] != -1:
        raise ValueError("self query")
    ids = np.r_[indices, first[1:]]
    graph = rel[np.ix_(ids, ids)]
    return dict(
        anchors=[events[i] for i in indices],
        queries={
            int(k): events[i] for k, i in zip(patterns[1:], first[1:], strict=True)
        },
        missing=sorted(set(range(1 << len(indices))) - set(patterns[1:])),
        score=len(first) - 1,
        directed=int(graph.sum()),
        future=[np.flatnonzero(row).tolist() for row in graph],
    )


def select():
    info, packet = load()
    events, rel = mixed.panel(info, packet, "contacts")
    used, best, idx = hill.maximize(rel, 256, False, target=63)
    claim = subset(events, rel, idx)
    if best != claim["score"]:
        raise ValueError("different order")
    return dict(
        first75=len(events),
        used=used,
        ids=idx.tolist(),
        **claim,
        five=subset(events, rel, idx[:5]),
    )


def graph(panel):
    n = len(panel["future"])
    rel = np.zeros((n, n), bool)
    for i, row in enumerate(panel["future"]):
        rel[i, row] = True
    return rel


def fit():
    doc = json.loads((HERE / "panel.json").read_bytes())
    return {
        name: dimension.embed(graph(panel), panel["anchors"])
        for name, panel in [("five", doc["five"]), ("six", doc)]
    }


if __name__ == "__main__":
    print(json.dumps(dict(select=select, fit=fit)[sys.argv[1]](), indent=1))
