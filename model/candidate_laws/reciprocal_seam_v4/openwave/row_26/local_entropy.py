"""Boundary-resolved exchange reading of the two active holders on a Level 4 copy."""

import argparse
from collections import defaultdict
from hashlib import sha256
from math import log, sqrt
import json
from pathlib import Path

import numpy as np

from . import opposite as o, relay, transfer

OUT = Path(__file__).with_suffix(".json")
# Keep rates in the same units as the whole-guide comparison.
ints = transfer.ints


def panels(case, ref):
    """Return the six subnormalised columns and every reachable local block."""
    s, give, _, f, u = relay.prepare(case["ranks"])
    stop = ref["stop"]
    (k,) = s.layers[stop % 4]
    i, j = s.edges[k]
    assert [case["sites"][i], case["sites"][j]] == ref["contact"]
    edge = transfer.EDGES.index((i, j))
    cuts = [
        m
        for m, ends in enumerate(transfer.EDGES)
        if len({i, j}.intersection(ends)) == 1
    ]
    bit = f[:, edge] > 0 if edge == 2 else f[:, edge] < 0
    hit = np.zeros(len(f), dtype=bool)
    hit[give] = True
    v = np.eye(len(f))[:, give] @ o.LINES
    for step in range(stop):
        for m in s.layers[step % 4]:
            if step >= 4:
                assert np.array_equal(bit, bit[s.swaps[m]])
            hit |= hit[s.swaps[m]]
        v = u[step % 4] @ v
    assert np.linalg.norm(v[~hit]) < 1e-12

    groups = defaultdict(lambda: defaultdict(dict))
    for h in np.flatnonzero(hit):
        w = s.words[h]
        pair = w[i], w[j]
        key = (*f[h, cuts].tolist(), *sorted(pair))
        other = tuple(x for a, x in enumerate(w) if a not in (i, j))
        local = (*pair, int(f[h, edge]), bool(bit[h]))
        # On a tree with this fixed cut, other field readings are unique.
        block = groups[key][local]
        assert other not in block
        block[other] = h

    def rays(sign, t):
        mark = 0.5 + t * np.array([1, sign])
        return np.column_stack(
            [
                v * np.sqrt((1 - mark) / 2),
                (bit[:, None] * v) * np.sqrt(mark / 2),
                (~bit[:, None] * v) * np.sqrt(mark / 2),
            ]
        )

    return cuts, groups, [rays(sign, t) for sign in (-1, 1) for t in o.SHIFTS]


def wedge(outcomes, z):
    """Probability of this label twice AND odd local swap. Mismatch gives zero."""
    env = sorted(set().union(*(set(x) for x in outcomes.values())))
    panel = np.zeros((2, len(env), z.shape[1]), complex)
    assert len(outcomes) <= 2
    for j, row in enumerate(outcomes.values()):
        for name, h in row.items():
            panel[j, env.index(name)] = z[h]
    a, b = panel.reshape(2, -1)
    # Only distinct environments contribute to the antisymmetric projection.
    power = np.sum(abs(panel) ** 2)
    return power, np.sum(abs(np.outer(a, b) - np.outer(b, a)) ** 2) / 2


def derive(rows, ref):
    """Decode the measured block weights and odd rates, including rounding."""
    entropy = np.zeros(2)
    for row in rows:
        w, a, d, b, c, e = np.asarray(row[-6:]) / transfer.UNIT
        gap = sqrt(w * w - 4 * d)
        entropy += 2 * log((w + gap) / (w - gap)) / gap * np.array([b - a, e - c])
    work = np.array([x["work_slope"] for x in ref["variations"]]) / transfer.UNIT
    det = work[0] * entropy[1] - work[1] * entropy[0]
    alpha = -work[1] / work[0]
    return dict(
        entropy_slopes=ints(entropy),
        work_slopes=ints(work),
        determinant=ints(det),
        alpha=ints(alpha),
        equal_work_slope=ints(entropy[1] + alpha * entropy[0]),
    )


def one(case, ref):
    cuts, groups, rays = panels(case, ref)
    static = 0.0
    weights = []
    rows = []
    for key, outcomes in sorted(groups.items()):
        weights_i, dets = np.array([wedge(outcomes, z) for z in rays]).T
        w = weights_i[0]
        assert np.ptp(weights_i) < 1e-12
        weights.append(w)
        # A bit constant on this sector cannot dephase its internal coherence.
        if len({local[-1] for local in outcomes}) == 1:
            assert np.ptp(dets) < 1e-12
            static += dets[0]
            continue
        rows.append([*key, ints(w), *ints(dets[[0, 1, 2, 3, 5]])])
    assert abs(sum(weights) - 1) < 1e-12
    return dict(
        contact=ref["contact"],
        stop=ref["stop"],
        boundary_edges=[list(transfer.EDGES[j]) for j in cuts],
        blocks=len(groups),
        matched=ints(np.dot(weights, weights)),
        constant_odd=ints(static),
        varying=rows,
        decoded=derive(rows, ref),
    )


def read():
    ref = o.OUT.read_bytes()
    sample = relay.OUT.read_bytes()
    guides = json.loads(ref)
    assert sha256(sample).hexdigest() == guides["relay_sha256"]
    return dict(
        opposite_sha256=sha256(ref).hexdigest(),
        unit=transfer.UNIT,
        columns=[
            "boundary...",
            "first_label",
            "second_label",
            "weight",
            "opposite_minus",
            "reference",
            "opposite_plus",
            "same_minus",
            "same_plus",
        ],
        cases=[
            one(c, r)
            for c, r in zip(json.loads(sample)["cases"], guides["cases"], strict=True)
        ],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    text = json.dumps(read(), indent=2) + "\n"
    if p.parse_args().write:
        OUT.write_text(text)
    assert text == OUT.read_text()
