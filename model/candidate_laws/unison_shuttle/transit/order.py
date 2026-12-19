"""Read subsets of anchor closes comparable to other closes on the same history."""

import json
from pathlib import Path
import sys

import numpy as np

from . import surveys
from ..current.read import layers
from ..cycles.paths import arrangements

HERE = Path(__file__).parent
LABEL = 100
RADIUS = 21
PANELS = {
    "short": [387, 655, 676, 994, 985, 226],
    "held": [473, 565, 1076, 1204, 1019, 227],
}
RULES = ("contacts", "rings", "versions", "transfers", "consent")


def rings(faces):
    """One simultaneous hop through each shared corner."""
    groups = [[] for _ in range(max(map(max, faces)) + 1)]
    for i, row in enumerate(faces):
        for j in row:
            groups[j].append(i)
    assert set(map(len, groups)) == {5, 6}
    return [np.array([g for g in groups if len(g) == m]) for m in (5, 6)]


def panels(info, tape):
    if "seed" in info or info["passes"] < LABEL + RADIUS:
        raise ValueError("expected a complete delivered comparison")
    mesh, left, right, old, _, new = arrangements(info, tape["lab"])
    visits = {
        t: layers(mesh, left[t], right[t])
        for t in range(LABEL - RADIUS, LABEL + RADIUS)
    }
    return (
        mesh.pair,
        visits,
        old != new,
        np.array(info["neighbors"]),
        rings(info["faces"]),
    )


def trace(data, anchors, rule, label=LABEL, radius=RADIUS):
    """Propagate one bit per anchor to exactly the comparable closes."""
    pair, visits, moved, neighbors, groups = data
    result = []
    for step in (-1, 1):
        words = np.zeros(len(neighbors), np.uint32)
        words[anchors] = 1 << np.arange(len(anchors))
        rows = []
        for gap in range(radius):
            t = label + gap if step > 0 else label - gap - 1
            old = words.copy()
            if rule == "versions":
                words |= np.bitwise_or.reduce(old[neighbors], axis=1)
            elif rule == "consent":
                words.fill(np.bitwise_or.reduce(old))
            else:
                if rule not in ("contacts", "rings", "transfers"):
                    raise ValueError("unrecognized route")
                for e in visits[t][::step]:
                    if rule == "transfers":
                        e = e[moved[t, e]]
                    i, j = pair[e].T
                    words[i] = words[j] = words[i] | words[j]
                if rule == "rings":
                    for group in groups:
                        joined = np.bitwise_or.reduce(old[group], axis=1)
                        np.bitwise_or.at(words, group, joined[:, None])
            rows.append(words.copy())
        result.append(rows)
    return np.asarray(result)


def summary(words):
    counts = np.bincount(words.ravel(), minlength=64)[1:-1]
    return dict(
        present=int(np.count_nonzero(counts)),
        missing=(np.flatnonzero(counts == 0) + 1).tolist(),
    )


def receipts(words):
    out = []
    for mask in range(1, 63):
        past, future = (words == mask).sum(axis=(1, 2)).tolist()
        if past + future == 0:
            continue
        dist, direction, address = np.argwhere(words.transpose(1, 0, 2) == mask)[
            0
        ].tolist()
        t = LABEL + (2 * direction - 1) * (dist + 1)
        out.append(dict(mask=mask, past=past, future=future, probe=[t, address]))
    return out


PATCH = {
    "short": [0, 654, 572, 1204, 1019],
    "held": [0, 1244, 565, 1204, 1019],
}


def patch(data, name):
    anchors = PATCH[name]
    early, late = trace(data, anchors, "rings")[:, 6]
    rows = []
    taken = set(anchors)
    for mask in range(1, 31):
        a, b = np.flatnonzero(early == mask), np.flatnonzero(late == mask)
        aa, bb = sorted(set(a) - taken), sorted(set(b) - taken)
        first = bool(aa) and mask != 28
        chosen = int(aa[0] if first else bb[0])
        taken.add(chosen)
        rows.append(
            dict(
                mask=mask,
                past=len(a),
                future=len(b),
                probe=[93 if first else 107, chosen],
            )
        )
    # Recompute direct reach between the selected outer layers, including
    # all disjoint-mask pairs for which anchor transitivity is silent.
    past = [r["probe"][1] for r in rows if r["probe"][0] == 93]
    future = [r["probe"][1] for r in rows if r["probe"][0] == 107]
    words = trace(data, past, "rings", label=93, radius=14)[1, -1]
    assert np.all(words[future] == 2 ** len(past) - 1)
    assert len(set(anchors + past + future)) == 35
    return dict(anchors=anchors, rows=rows, cross=len(past) * len(future))


def score(info, tape, digest, name):
    data = panels(info, tape)
    anchors = PANELS[name]
    observed = trace(data, anchors, "contacts")
    controls = {k: summary(trace(data, anchors, k)) for k in RULES[1:]}
    return dict(
        digest=digest,
        patch=patch(data, name),
        anchors=anchors,
        label=LABEL,
        radius=RADIUS,
        probes=int(observed.size),
        rows=receipts(observed),
        controls=controls,
        other_anchors={
            key: summary(trace(data, panel, "contacts"))
            for key, panel in PANELS.items()
            if key != name
        },
    )


def run(first, second):
    return {
        key: score(*surveys.open_survey(root, 0), key)
        for key, root in zip(PANELS, (first, second), strict=True)
    }


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
