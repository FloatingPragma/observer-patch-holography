"""Exact domain of dependence of the two exterior panels."""

from collections import defaultdict, deque
from fractions import Fraction as F

from . import q_exterior as x


def distance(g, contacts):
    dist = {g.index[t]: 0 for d in contacts for t in (d, d[::-1])}
    queue = deque(dist)
    while queue:
        i = queue.popleft()
        for a, b in g.boundary[i]:
            j = g.index.get((b, a))
            if j is not None and j not in dist:
                dist[j] = dist[i] + 1
                queue.append(j)
    return dist


def test_support_and_observers():
    g, kicks, panels = x.apparatus()
    _, h, panel, ids = x.q.apparatus()
    names = set(h.values()) | {a for d in kicks for a in d}
    for arm, count in zip(panels, (62, 67), strict=True):
        ends = {a for d in arm for a in d}
        assert len(ends) == count and names.isdisjoint(ends)
        names |= ends
    assert x.q.CLOCK in panels[0]
    assert len({frozenset(d) for arm in panels for d in arm}) == 72
    base = x.q.sharp(h, panel, ids[0], False)
    for word, i in zip(x.q.NAMES, ids, strict=True):
        marked = x.q.sharp(h, panel, i, False)
        changes = defaultdict(F)
        if "B" in word:
            x.q.fb.add(changes, panel.edges[1], 4)
        if "C" in word:
            x.q.fb.add(changes, panel.edges[2], -4)
        assert all(
            marked[d] - base[d] == changes[d]
            for d in marked.keys() | base.keys() | changes.keys()
        )

    src = distance(g, kicks + list(panel.edges[1:]))
    dst = distance(g, panels[0] + panels[1])
    rim = {
        i for i, bd in enumerate(g.boundary) if any(t[::-1] not in g.index for t in bd)
    }
    assert len(src) == len(dst) == len(g.area) == 329
    assert len(rim) == 73
    assert (min(src[i] for i in rim), min(dst[i] for i in rim)) == (6, 3)
    assert max(src[i] + dst[i] for i in src) == 10


def test_last_ring_matters_without_magnetic_pulses():
    g, kicks, panels = x.apparatus()
    taps = panels[0] + panels[1]
    short = x.q.apparatus()[0].chart
    short.rows.update(g.rows)
    x.extend(short, kicks, 5)
    assert len(short.area) == 237
    assert all(d in short.index for t in taps for d in (t, t[::-1]))

    def readings(chart):
        e = defaultdict(F)
        x.q.fb.add(e, kicks[1], 4)  # BD minus AD, no other launch contrast
        z = [F()] * len(chart.area)
        for _ in range(11):
            e, z = x.q.fb.step(chart, (e, z))
            yield [e[d] for d in taps]

    full, partial = list(readings(g)), list(readings(short))
    assert full[:10] == partial[:10]
    diff = [a - b for a, b in zip(full[10], partial[10], strict=True)]
    assert sum(bool(t) for t in diff) == 14
    assert diff[taps.index((1597176970, 1597176973))] == -F(352, 1537671920841)
