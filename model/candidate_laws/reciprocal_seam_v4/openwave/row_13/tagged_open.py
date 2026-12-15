"""Can the original three ordered signs survive two inter-group openings?"""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import neutral_reach as n

OUT = Path(__file__).with_suffix(".json")
t = n.pair.t
SCALE = 10**12


def trials(side, slot):
    source = n.pair.N_PHASE if side == "N" else n.pair.P_PHASE
    data, init = n.pair.lines(side, json.loads(source.read_bytes()))
    g, _ = t.f.panel(side)
    assert np.array_equal(data[0], g.data[0])
    state, src = t.extension(g, side)
    w, stride, codes, cuts = state
    groups = t.groups(w, 4 if side == "N" else 5)
    tag = np.logical_or.reduce(groups)
    pos = np.nonzero(w)[1].reshape(-1, 9)
    left = pos[:, 3] > pos[:, 2] + 1
    right = pos[:, 6] > pos[:, 5] + 1
    gap = left & right
    touch = ~left & ~right
    assert not gap[src].any()
    eye = np.eye(5)
    even = np.linalg.multi_dot([(eye + g.signs[i]) / 2 for i in (0, 2, 4)])
    # Odd answers on all 15 pairs, keeping a common ordering by positive rank.
    odd_pairs = []
    for i, j in combinations(range(6), 2):
        swap = g.signs[j - 1]
        for k in range(j - 2, i - 1, -1):
            swap = g.signs[k] @ swap @ g.signs[k]
        odd_pairs.append((eye - swap) / 2)
    np.testing.assert_allclose(sum(odd_pairs), 9 * eye, rtol=0, atol=1e-12)
    tr = [(eye + z - 1j * (eye - z)) / 2 for z in g.signs]
    turns = [t.m.gate(i, state, tr) for i in range(11)]
    phase = np.exp(-1j * (cuts**2).sum(1) / 108)[:, None, None]
    # Remove the same constant exterior prefix from all bills.
    field = (cuts**2).sum(1) / 108
    actions = []
    for k in range(11):
        dest = codes.searchsorted(
            codes + (w[:, k + 1] - w[:, k]) * (stride[k] - stride[k + 1])
        )
        pair = (w[:, k] == 1) & (w[:, k + 1] == 1)
        ranks = (w[:, :k] == 1).sum(1)
        actions.append(
            (dest, [(pair & (ranks == i), s) for i, s in enumerate(g.signs)])
        )

    def odd(v, k):
        dest, blocks = actions[k]
        sw = v[dest]
        for rows, sign in blocks:
            sw[rows] = sign @ v[rows]
        return t.gram((v - sw) / 2)

    launch = np.zeros((len(w), 5, 2), complex)
    launch[src] = init
    clicked = [even @ launch * (gr & touch)[:, None, None] for gr in groups]
    fail = launch - sum(clicked)
    collected = {}
    for j, v in enumerate([launch, fail, *clicked]):
        label = tag if j < 2 else groups[j - 2]
        h = t.gram(v)
        bills = []
        for count in range(9):
            assert not v[gap].any()
            if count == 0:
                assert not v[w[:, 1] != 0].any()
            assert not v[w[:, 0] != 0].any()
            edges = np.flatnonzero(slot[-11:] == 1 + count % 7)
            cost = v.reshape(-1, 2).conj().T @ (field[:, None, None] * v).reshape(-1, 2)
            bills.append(cost + sum(np.pi / 2 * odd(v, k) for k in edges))
            if count == 8:
                held = v * phase
            v *= phase
            for k in edges:
                turns[k](v)
                if count == 8 and k != 3:
                    turns[k](held)
        assert not held[gap].any()
        np.testing.assert_allclose(t.gram(v), h, atol=3e-12, rtol=0)
        assert not v[gap & ~((w[:, 4] == 0) & (w[:, 8] == 0))].any()
        rec = dict(
            input=h,
            any_gap=t.gram(v[gap]),
            layout_gap=t.gram(v[gap & tag]),
            odd_gap=sum(t.gram(p @ v[gap & tag]) for p in odd_pairs) / 15,
            terminal_tag=t.gram(even @ v[tag]),
            tag_gap=t.gram(even @ v[gap & tag]),
            repeat_gap=t.gram(even @ v[gap & label]),
            bills=np.array(bills),
        )
        collected[str(j)] = rec
    return collected


def observations(side, slot):
    data = trials(side, slot)
    raw, miss, *labels = list(data.values())

    def read(key):
        return miss[key] + sum(z[key] for z in labels)

    assert np.max(abs(read("input") - np.eye(2))) < 1e-10
    opened = sum(z["repeat_gap"] for z in labels)
    measured = read("bills")
    base = raw["bills"]
    records = dict(
        free_odd=raw["odd_gap"],
        marked_odd=read("odd_gap"),
        free_layout=raw["layout_gap"],
        marked_layout=read("layout_gap"),
        free_tag=raw["terminal_tag"],
        free_gap=raw["any_gap"],
        free_both=raw["tag_gap"],
        marked_tag=read("terminal_tag"),
        marked_gap=read("any_gap"),
        marked_both=read("tag_gap"),
        marked_initial=sum(z["input"] for z in labels),
        marked_repeat=opened,
        repeat_by_minority=np.stack([z["repeat_gap"] for z in labels]),
        free_prices=base,
        marked_prices=measured,
        measurement_debit=measured[0] - base[0],
        free_debit=base[-1] - base[0],
        marked_debit=measured[-1] - base[0],
        extra_debit=measured[-1] - base[-1],
    )

    def pack(x):
        return t.facts(x) if x.ndim == 2 else [t.facts(row) for row in x]

    return {k: pack(z) for k, z in records.items()}


def report():
    holders, slot = n.chart()
    manifest = json.loads(n.f.OUT.read_bytes())["manifest"]
    assert t.UNIT == SCALE
    return dict(
        manifest=manifest,
        holders=holders[-12:],
        slots=slot[-11:].tolist(),
        scale=SCALE,
        **{s: observations(s, slot) for s in "NP"},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
