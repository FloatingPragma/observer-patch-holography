"""A single bank bit forced by the final two gaps. Integer support proof."""

from itertools import permutations, product
import json
from pathlib import Path

import numpy as np

from . import idle_gap as idle

OUT = Path(__file__).with_suffix(".json")
g = idle.gap
UNIT = 672


def scan():
    homes, slots = g.first.d.launch.n.chart()
    links = {
        i: tuple(k for k in range(g.LEFT - 1, 455) if slots[k] == 1 + (i - 1) % 7)
        for i in range(1, 27)
    }
    # Occupation support, permitting every stay or swap, in either order.
    front = [{tuple(k for k in range(446, 456) if h != k) for h in range(446, 456)}]
    for active in links.values():
        new = front[-1].copy()
        for k in active:
            new |= {g.swap(row, k) for row in new}
        assert min(row[0] for row in new) >= g.LEFT
        front.append(new)
    return homes, links, front


def arms(side, place, orders):
    for i in orders:
        weak = [
            (4 if j == i else 5) if side == "N" else (5 if j == i else 4)
            for j in range(3)
        ]
        for blocks in product(*(set(permutations((1, 1, q))) for q in weak)):
            yield g.word(place, sum(blocks, ()))


def swap(w, k):
    j = k - g.LEFT
    assert 0 <= j < len(w) - 1
    return w[:j] + (w[j + 1], w[j]) + w[j + 2 :]


def retreat(target, mark, links, front):
    """All rank words compatible with the goal immediately BEFORE the mark."""
    for step in range(26, mark - 1, -1):
        for k in links[step]:
            if k < g.LEFT:
                assert all(w[0] == 0 for w in target)
                continue
            target |= {swap(w, k) for w in target}
        target = {
            w
            for w in target
            if tuple(i for i, x in enumerate(w, g.LEFT) if x) in front[step - 1]
        }
    return target


def bound(w, active):
    r = g.price(w)
    delta = [r - g.price(swap(w, k)) for k in active if k >= g.LEFT]
    return UNIT * r - sum(UNIT // 2 * d + d * d for d in delta)


def guards(records, mark, links, front):
    words = retreat(set(records), mark, links, front)
    return dict(
        mark=mark,
        final_words=len(records),
        compatible=len(words),
        lower_numerator=min(bound(w, links[mark]) for w in words),
    )


def filter_b(panel, costs, u, cutoff):
    """Project below the cutoff by the three commuting active blocks."""
    low = costs.astype(float)
    g0 = 27 * np.pi
    for edge in (1, 5, 7):
        gate, peer = panel.gates[edge]
        d = (costs - costs[peer])[:, None, None] / 2
        h = np.hypot(g0, d)
        v = (gate @ u.reshape(-1, u.shape[-1])).reshape(u.shape)
        u = (u + (g0 * v - d * u) / h) / 2
        low -= (d + d * d / (h + g0))[:, 0, 0]
    assert abs(low - cutoff).min() > 0.005
    u[low > cutoff] = 0
    return u


def check_p(slots, cutoff):
    """At B2 insert just the low half of the binary bank reading."""
    panel, _ = idle.packed.t.f.panel("P")
    w = panel.data[0]
    _, x = idle.lines.lines("P", json.loads(idle.lines.P_PHASE.read_bytes()))
    costs = np.array([g.price((0,) * 8 + tuple(row)) for row in w])
    tag = idle.packed.t.groups(w, 5)[2]
    idx = np.flatnonzero(tag & (costs == 30))
    even = np.linalg.multi_dot([(np.eye(5) + panel.signs[j]) / 2 for j in (0, 2, 4)])
    i = np.argmax(even.diagonal())
    ray = even[:, i] / np.sqrt(even[i, i])
    start = np.zeros((len(w), 5, len(idx)), complex)
    start[idx, :, np.arange(len(idx))] = ray
    u = (panel.layer([2, 6]) @ start.reshape(-1, len(idx))).reshape(start.shape)
    u = filter_b(panel, costs, u, cutoff)
    ops, front, _ = idle.packed.cone(slots)
    first = ops.index((2, None))
    body, rank = np.unique(w[w != 0].reshape(-1, 9), axis=0, return_inverse=True)
    init = {p: np.zeros((len(body), 5, len(idx)), complex) for p in front[first]}
    for i, row in enumerate(w):
        where = tuple(np.flatnonzero(row) + 446)
        if where in init:
            init[where][rank[i]] = u[i]
    mat = ray.conj() @ idle.transmit(
        body, panel.signs, ops[first:], front[first:], init
    )
    prices = np.array([g.price(g.word(g.END, row)) for row in body])
    transfer = mat[idle.packed.t.groups(body, 5)[2] & (prices == 7)]
    hits = np.linalg.norm(transfer @ (ray.conj() @ x[idx]), axis=0) ** 2
    return dict(
        joint_at_1e18=np.rint(hits * idle.SCALE).astype(np.int64).tolist(),
        frobenius=round(float(np.linalg.norm(transfer)), 12),
    )


def report():
    homes, links, front = scan()
    targets = [
        {s for s in layer if s[3] - s[2] >= 3 and s[6] - s[5] >= 3} for layer in front
    ]
    n = {k: set() for k in (8, 23, 24)}
    total = 0
    for loc in sorted(targets[-1]):
        rows = list(arms("N", loc, range(3)))
        total += len(rows)
        cheap = {w for w in rows if g.price(w) < 17}
        if not cheap:
            continue
        for w in cheap:
            mark = (
                24
                if loc[0] == 443
                else (23 if loc[-1] == 454 or w[443 - g.LEFT] == 5 else 8)
            )
            n[mark].add(w)
    n = [guards(ws, mark, links, front) for mark, ws in n.items()]
    p = {}
    for order, r in ((2, 24), (1, 30), (2, 7)):
        words = {w for w in arms("P", g.END, [order]) if g.price(w) == r}
        p[str(r)] = guards(words, 2, links, front)
    return dict(
        manifest=json.loads(idle.OUT.read_bytes())["manifest"],
        first_place=g.LEFT,
        holders=homes[g.LEFT :],
        links=links,
        candidate_counts=[len(x) for x in targets],
        denominator=UNIT,
        N_words=total,
        N=n,
        P=p,
        control={
            str(k): check_p(g.first.d.launch.n.chart()[1], k) for k in (29.75, 31.98)
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
