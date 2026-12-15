"""Two openings one whole sweep apart, counting both answers and the price of the first."""

import json
from pathlib import Path

import numpy as np

from . import tagged_open as first

OUT = Path(__file__).with_suffix(".json")
t = first.t
START = 442


def cone(slots):
    """All occupied positions through the last stop. Retain both move and stay."""
    patterns = {
        tuple(k for k in range(446, 456) if k != hole) for hole in range(446, 456)
    }
    for n in range(16):
        for k in np.flatnonzero(slots == n % 7 + 1):
            if k + 1 < min(map(min, patterns)):
                continue
            patterns |= {
                tuple(sorted(i + int(i == k) - int(i == k + 1) for i in layout))
                for layout in patterns
            }
    assert min(map(min, patterns)) == START
    return sorted(patterns)


def chart(g, side, slots):
    w0 = g.data[0]
    body = np.unique(w0[w0 != 0].reshape(-1, 9), axis=0)
    paths = cone(slots)
    assert len(paths) == 330 and len(body) == 252
    width = 456 - START
    w = np.zeros((len(paths), len(body), width), dtype=int)
    for block, pos in zip(w, paths, strict=True):
        block[:, np.array(pos) - START] = body
    stride = 6 ** np.arange(width - 1, -1, -1, dtype=np.int64)
    w = w.reshape(-1, width)
    w = w[(w @ stride).argsort()]
    codes = w @ stride
    cuts = np.cumsum(np.array(t.m.Q)[w], axis=1) - 3 * (side == "P")
    src = codes.searchsorted(g.data[2])
    assert np.array_equal(w[src, -10:], w0)
    return (w, stride, codes, cuts), src


def contact(k, data, signs, tr):
    w, stride, codes, cuts = data
    new = codes + (w[:, k + 1] - w[:, k]) * (stride[k] - stride[k + 1])
    mate = np.minimum(codes.searchsorted(new), len(codes) - 1)
    valid = codes[mate] == new
    # Use the original gate on the union of closed pairs for this particular edge.
    gate = t.m.gate(k, (w[valid], stride, codes[valid], cuts[valid]), tr)
    cc = (w[:, k] == 1) & (w[:, k + 1] == 1)
    ranks = (w[:, :k] == 1).sum(1)
    blocks = [(np.flatnonzero(cc & (ranks == i)), s) for i, s in enumerate(signs)]

    def turn(v):
        assert not v[~valid].any()
        a = v[valid]
        gate(a)
        v[valid] = a

    def odd(v):
        # A missing mate has zero amplitude. The post-turn result on each
        # queried matching must still be supported on the closed pairs.
        assert not v[~valid].any()
        a = v[mate]
        a[~valid] = 0
        for i, s in blocks:
            a[i] = s @ v[i]
        return t.gram((v - a) / 2)

    return turn, odd


def replay(side, slots, *, electric=True):
    path = first.n.pair.N_PHASE if side == "N" else first.n.pair.P_PHASE
    data, init = first.n.pair.lines(side, json.loads(path.read_bytes()))
    g, _ = t.f.panel(side)
    assert np.array_equal(data[0], g.data[0])
    (w, stride, codes, cuts), src = chart(g, side, slots)
    if not electric:
        cuts[:] = 0
    field = (cuts**2).sum(1) / 108
    phase = np.exp(-1j * field)[:, None, None]
    groups = t.groups(w, 4 if side == "N" else 5)
    pos = np.nonzero(w)[1].reshape(-1, 9)
    gap = (pos[:, 3] > pos[:, 2] + 1) & (pos[:, 6] > pos[:, 5] + 1)
    layout = gap & np.logical_or.reduce(groups)
    eye = np.eye(5)
    even = np.linalg.multi_dot([(eye + g.signs[i]) / 2 for i in (0, 2, 4)])
    tr = [(eye + s - 1j * (eye - s)) / 2 for s in g.signs]
    gates = [contact(k, (w, stride, codes, cuts), g.signs, tr) for k in range(13)]
    visits = [np.flatnonzero(slots[START:] == j + 1) for j in range(7)]

    def propagate(v, n):
        if slots[START - 1] == (n - 1) % 7 + 1:
            assert not v[w[:, 0] != 0].any()
        v *= phase
        for k in visits[(n - 1) % 7]:
            gates[k][0](v)

    def price(v, n):
        field_cost = v.reshape(-1, 2).conj().T @ (field[:, None, None] * v).reshape(
            -1, 2
        )
        return field_cost + sum(np.pi / 2 * gates[k][1](v) for k in visits[(n - 1) % 7])

    def tag(v):
        u = np.zeros_like(v)
        u[layout] = even @ v[layout]
        return u

    v = np.zeros((len(w), 5, 2), complex)
    v[src] = init
    base = price(v, 1)
    for n in range(1, 10):
        propagate(v, n)
    yes = tag(v)
    first_hit = t.gram(yes)
    pre = price(v, 9)
    first_price = price(yes, 9)
    after = first_price + price(v - yes, 9)
    x = np.concatenate([v, yes], axis=2)
    for n in range(10, 17):
        propagate(x, n)
    v, yes = np.split(x, 2, axis=2)
    no = v - yes
    for arm, norm in ((v, np.eye(2)), (yes, first_hit), (no, np.eye(2) - first_hit)):
        np.testing.assert_allclose(t.gram(arm), norm, atol=3e-12, rtol=0)
    both = t.gram(tag(yes))
    np.testing.assert_allclose(t.gram(yes[gap]), both, atol=3e-12, rtol=0)
    yes_end = price(yes, 16)
    return dict(
        first=first_hit,
        repeat=both,
        unmarked=t.gram(tag(v)),
        marked=both + t.gram(tag(no)),
        input=base,
        before=pre,
        after=after,
        free_end=price(v, 16),
        marked_end=yes_end + price(no, 16),
        tag_price=first_price,
        yes_end=yes_end,
    )


def report():
    holders, slots = first.n.chart()
    old = json.loads(first.OUT.read_bytes())
    out = dict(
        scale=t.UNIT,
        manifest=old["manifest"],
        holders=holders[START:],
        slots=slots[START:].tolist(),
    )
    for side in "NP":
        out[side] = {k: t.facts(h) for k, h in replay(side, slots).items()}
    return out


if __name__ == "__main__":
    result = report()
    OUT.write_text(json.dumps(result, indent=2) + "\n")
