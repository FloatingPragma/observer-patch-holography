"""Exact idle-price inequalities and a free 26-count test on both low pairs."""

import json
from pathlib import Path

import numpy as np

from . import free_pair_gap as lines
from . import packed_colour as packed
from . import wider_gaps as gap

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**18


def transmit(body, signs, ops, support, start):
    """Propagate only the columns admitted at release. No intermediate test."""
    # Electric field after each rank, starting with the compensating prefix.
    charge = np.array(packed.t.m.Q)[body]
    field = np.column_stack((-charge.sum(1), charge)).cumsum(1)
    assert not field[:, -1].any()
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in signs]
    code = 6 ** np.arange(8, -1, -1)
    exchange = []
    for j in range(8):
        swapped = body.copy()
        swapped[:, [j, j + 1]] = body[:, [j + 1, j]]
        peer = np.searchsorted(body @ code, swapped @ code)
        cc = (body[:, j] == 1) & (body[:, j + 1] == 1)
        order = (body[:, :j] == 1).sum(1)
        exchange.append((peer, [cc & (order == k) for k in range(5)]))

    def split(delta, v):
        a, b = np.array([gap.block(int(i)) for i in delta]).T
        return a[:, None, None] * v, b[:, None, None] * v

    for (_, link), allowed in zip(ops, support[1:], strict=True):
        nxt = {}
        for loc, v in start.items():
            if link is None:
                price = (field**2) @ np.diff([444, *loc, 455])
                nxt[loc] = np.exp(-1j * price / 108)[:, None, None] * v
                continue
            j = sum(i < link for i in loc)
            left, right = link in loc, link + 1 in loc
            if left and right:
                peer, masks = exchange[j]
                stay, go = split(field[peer, j + 1] ** 2 - field[:, j + 1] ** 2, v)
                out = stay + go[peer]
                for mask, turn in zip(masks, turns, strict=True):
                    out[mask] = turn @ v[mask]
                nxt[loc] = out
            elif left or right:
                delta = field[:, j] ** 2 - field[:, j + 1] ** 2
                stay, go = split(delta if left else -delta, v)
                for p, z in ((loc, stay), (gap.swap(loc, link), go)):
                    if p in allowed:
                        nxt[p] = nxt.get(p, 0) + z
            else:
                nxt[loc] = v
        start = nxt
    assert list(start) == [gap.END]
    return start[gap.END]


def analyse(side, ops, support):
    panel, _ = packed.t.f.panel(side)
    src = lines.N_PHASE if side == "N" else lines.P_PHASE
    data, x = lines.lines(side, json.loads(src.read_bytes()))
    w = data[0]
    np.testing.assert_array_equal(panel.data[0], w)
    even = np.linalg.multi_dot([(np.eye(5) + panel.signs[j]) / 2 for j in (0, 2, 4)])
    a = np.argmax(even.diagonal())
    ray = even[:, a] / np.sqrt(even[a, a])
    np.testing.assert_allclose(np.outer(ray, ray.conj()), even, atol=1e-12, rtol=0)
    start_price = np.array([gap.price(row) for row in np.pad(w, ((0, 0), (8, 0)))])
    weak, index = (4, 1) if side == "N" else (5, 2)
    words = w[w != 0].reshape(-1, 9)
    body, idx = np.unique(words, axis=0, return_inverse=True)
    tagged = packed.t.groups(w, weak)[index]
    launch = np.flatnonzero(
        tagged & np.isin(start_price, [12, 16] if side == "N" else [30])
    )
    start = {}
    for col, i in enumerate(launch):
        loc = tuple((np.flatnonzero(w[i]) + 446).tolist())
        assert loc[3] - loc[2] == loc[6] - loc[5] == 1
        if loc not in start:
            start[loc] = np.zeros((len(body), 5, len(launch)), complex)
        start[loc][idx[i], :, col] = ray
    amp = ray.conj() @ x[launch]
    transfer = ray.conj() @ transmit(body, panel.signs, ops, support, start)
    end_price = np.array([gap.price(gap.word(gap.END, row)) for row in body])
    tags = packed.t.groups(body, weak)

    def read(z):
        probes = packed.t.f.cuts.s.probes()
        return np.rint((abs(z @ probes) ** 2).sum(0) * SCALE).astype(np.int64).tolist()

    def row(cost, price, k):
        incoming = start_price[launch] == cost
        hit = tags[k] & (end_price == price)
        mat = transfer[hit][:, incoming]
        return dict(
            launch=cost,
            terminal=price,
            minority_rank=k + 1,
            rank_columns=int(incoming.sum()),
            terminal_orders=int(hit.sum()),
            initial=read(amp[incoming]),
            joint=read(mat @ amp[incoming]),
            transfer_norm=round(float(np.linalg.norm(mat, ord=2)), 12),
        )

    tests = (
        [row(12, 16, 1), row(16, 16, 1)]
        if side == "N"
        else [row(30, 24, 2), row(30, 30, 1)]
    )
    return dict(
        least=int(start_price.min()),
        tagged_least=int(start_price[tagged].min()),
        tests=tests,
    )


def report():
    homes, slots = gap.first.d.launch.n.chart()
    assert not np.isin(slots[437:], [5, 7]).any()
    ops, support, _ = packed.cone(slots)
    return dict(
        manifest=json.loads(packed.OUT.read_bytes())["manifest"],
        scale=SCALE,
        release=homes[446:],
        arrival=[homes[i] for i in gap.END],
        stop=26,
        **{side: analyse(side, ops, support) for side in "NP"},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
