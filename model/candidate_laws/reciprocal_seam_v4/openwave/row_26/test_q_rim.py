"""Exact support and first readable boundary contrasts on the Q patch."""

from collections import defaultdict
from fractions import Fraction as F

from . import q_release as q


def test_boundary_reports():
    p, h, panel, ids = q.apparatus()
    assert (
        p.faces["runs"]["level202-r3000"]
        == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    g = p.chart
    outside = {d for d in g.index if d[::-1] not in g.index}
    rim = {g.index[d] for d in outside}
    darts = {d for i in rim for d in g.boundary[i]}
    homes = {u for u, v in darts}
    incident = {i for (u, v), i in g.index.items() if u in homes}
    assert (len(rim), len(outside), len(darts), len(homes)) == (46, 148, 364, 265)
    assert homes.isdisjoint(set(h.values()) | set(q.CLOCK) | {1597177765})

    assert q.NAMES == ("AD", "AC", "BD", "BC")
    start = [q.sharp(h, panel, i, False) for i in ids]
    contrasts = []
    for word, e in zip(q.NAMES, start, strict=True):
        diff = defaultdict(F, {d: e[d] - start[0][d] for d in set(e) | set(start[0])})
        expected = defaultdict(F)
        if "B" in word:
            q.fb.add(expected, (h["A"], h["B"]), 4)
        if "C" in word:
            q.fb.add(expected, (h["C"], h["D"]), -4)
        assert {d: v for d, v in diff.items() if v} == expected
        state = diff, [F()] * len(g.boundary)
        for _ in range(4):
            field, z = state
            # Every affected bridge has both incident faces inside the chart.
            assert all(
                d in g.index and d[::-1] in g.index and u not in homes
                for d, v in field.items()
                if v
                for u in d
            )
            assert all(z[i] == 0 for i in incident)
            state = q.fb.step(g, state)
            assert all(state[1][i] == 0 for i in rim)
            assert all(state[0][d] == 0 for d in outside)
        contrasts.append(state[0])

    hits = {d for d in darts if any(e[d] for e in contrasts)}
    assert len(hits) == 62 and len({g.index[d] for d in hits}) == 32
    for face, d, scale, signals in (
        (50, (1597174080, 1597174083), 26244, [0, -5, 9, 4]),
        (93, (1597174404, 1597174407), 8748, [0, -7, 7, 0]),
    ):
        a, b = d
        assert a in g.rows[b] and b in g.rows[a] and g.index[d] == face
        assert [scale * e[d] for e in contrasts] == signals
        assert [-scale * e[b, a] for e in contrasts] == signals
