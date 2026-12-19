"""What can static, reciprocal phase conventions hide on Loom's charged exchanges?"""
from collections import defaultdict
import json

import numpy as np

from . import exchange_sum as es

# Measured edges in the comparison graph. These are not chronological paths.
ODD = {
    "L2-6093": (-1, [136, 292, 295, 294, 213, 215, 212, 200, 272]),
    "L2-7093": (1, [160, 224, 208, 192, 176]),
    "L2-8093": (1, [0, 64, 48, 32, 16]),
    "L2-9093": (-1, [120, 256, 184, 196, 276]),
}


def alternatives(arms):
    """Minimum distance to -1 over all products of native and reflected roots."""
    choices = np.ones(1, complex)
    for arm, direction in arms:
        if arm["age"] != 1 or abs(arm["cross"]) <= .01 or direction not in (-1, 1):
            raise ValueError("outside fresh analyser bounds")
        z = arm["cross"]*np.exp(-1j*np.pi/6)
        root = z/z.conjugate()
        choices = np.r_[choices, choices*(root if direction == 1 else root.conjugate())]
    return float(min(abs(choices+1)))


def links(info, rows):
    """Index by charge sign and direction at the earlier end of the crossing."""
    raw = es.sphere._codes(info).reshape(len(info["faces"]), -1, 3)
    arcs = {-1: defaultdict(list), 1: defaultdict(list)}
    for arm in rows[:, 0]:
        if arm["age"] != 1:
            continue
        i, j, t = map(int, (arm["origin"], arm["end"], arm["write"]))
        mark = int(raw[i, t-1, 0])//27-1
        arcs[mark][i, j].append(arm)
    return arcs


def opposite(arcs):
    """Pair in write order, without reusing a sign."""
    rows = []
    for (i, j), forward in arcs.items():
        if i < j:
            rows.extend(zip(forward, arcs.get((j, i), [])))
    return np.array(rows)


def compare(key, arcs):
    """Odd cycle and two measurements in the same direction with different marks."""
    mark, path = ODD[key]
    if len(path) % 2 == 0:
        raise ValueError("need odd parity")
    cycle = []
    for i, j in zip(path, path[1:]+path[:1], strict=True):
        if (i, j) in arcs[mark]:
            cycle.append((arcs[mark][i, j][0], 1))
        else:
            cycle.append((arcs[mark][j, i][0], -1))
    steps = [int(a["write"])*s for a, s in cycle]
    shared = arcs[-1].keys() & arcs[1].keys()
    candidates = []
    for edge in sorted(shared):
        a, b = arcs[-1][edge][0], arcs[1][edge][0]
        if min(abs(a["cross"]), abs(b["cross"])) > .01:
            candidates.append((alternatives([(a, 1), (b, -1)]), edge, int(a["write"]), int(b["write"])))
    return dict(mark=mark, path=path, signed_writes=steps, cycle_gap=alternatives(cycle),
                shared=len(shared), bridge=max(candidates))


def frames(d, counts):
    summaries, pairs = {}, []
    first = 0
    for key, c in counts.items():
        info, *_ = es.booking(key)
        arcs = links(info, d[first:first+c["used"]])
        first += c["used"]
        row = compare(key, arcs)
        for label, mark in (("vacancies", -1), ("doubles", 1)):
            data = opposite(arcs[mark])
            witness = es.witnesses(data)["(1, 1)"]
            trace = []
            for t, i, j in witness["rows"]:
                selected = (data[:, 0]["origin"] == i) & (data[:, 0]["write"] == t)
                arm, = data[selected, 1]
                trace.append([i, j, t, int(arm["write"])])
            row[label] = dict(count=len(data), trace=trace, gap=witness["margin"])
            pairs.append(data)
        summaries[key] = row
    obs = np.vstack(pairs)
    return dict(histories=summaries, fresh=len(obs),
                zero_turn=float(es.score(obs, 0., 0.)[0].sum()), common=es.common(obs))


if __name__ == "__main__":
    print(json.dumps(frames(*es.panel()), indent=2, allow_nan=False))
