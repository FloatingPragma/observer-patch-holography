"""Independent support, geometry, price and interval checks of the finite past."""

import json
from itertools import pairwise

import networkx as nx
import numpy as np
from mpmath.ctx_iv import MPIntervalContext

from . import field_prefix as p


def test_registration_and_closure():
    homes, active, charge = p.read()
    other = json.loads(p.FILE.with_name("field_rank.json").read_bytes())
    for j, opening, i, raw, electric, peers in other["exceptions"]:
        n = opening[0] - p.BASE
        if n in homes:
            rec = homes[n]
            assert rec["joined"] == [
                j,
                np.array([tuple(opening)], p.panel.stream.ROW).tobytes().hex(),
            ]
            assert (
                rec["row"] == raw and rec["electric"] == electric and rec["index"] == i
            )
            assert rec["neighbours"] == [[h - p.BASE, load] for h, _, _, load in peers]
    assert other["vacancy_path"] == [p.BASE + n for n in p.SENSORS]
    assert [charge[n] for n in p.SENSORS] == [-3, 0, 1, None]
    views = list(p.geometry(homes))
    assert len(views) == 28
    for y in views:
        a, b, c = y[2::-1] - y[3]
        assert abs(int(a @ np.cross(b, c))) == 4
    events = p.past(active, p.STOPS[-1])
    # The fifth 284 visit uses 17 events. Reading J and B+ adds one event.
    assert sorted(p.past(active, (5, 0, 0, 0)) + [(2, 28, 274, 275)]) == events
    edges = nx.Graph([(a, b) for _, _, a, b in events])
    assert nx.is_tree(edges) and len(edges) == 11
    assert len(events) == 18
    assert {a for a in edges if charge[a] is None} == {274}
    assert [(t, r) for t, r, a, b in events if (a, b) == (284, 287)] == [
        (1, 27),
        (2, 27),
    ]
    # Check directly that the event list at each home is an initial segment
    # of its full list, including all earlier eligible neighbours.
    for stops in p.STOPS:
        prefix = p.past(active, stops)
        assert set(prefix) <= set(events)
        for home in edges:
            full = sorted(
                (t, r, b) for b, (r, _) in active[home].items() for t in range(1, 4)
            )
            got = [
                (t, r, b if a == home else a) for t, r, a, b in prefix if home in (a, b)
            ]
            assert got == full[: len(got)]
            if home in p.SENSORS:
                assert len(got) == stops[p.SENSORS.index(home)]
        possible = {274}
        for _, _, a, b in prefix:
            if {a, b} & possible:
                possible.update((a, b))
        assert possible == set(p.SENSORS[2 - p.STOPS.index(stops) :])
    # Outside the finite past: cycle and a possible incoming vacancy path.
    cycle = (277, 298, 299, 296, 276, 279, 277)
    assert all(b in active[a] for a, b in pairwise(cycle))
    assert charge[293] is None
    path = (293, 301, 298, 277, 285, 287, 284)
    assert [active[a][b][0] for a, b in pairwise(path)] == [13, 9, 7, 10, 12, 27]


def test_hit_margins_and_sparse_replay():
    _, active, charge = p.read()
    # Each prior crossing can add at most four thirds to that link.
    for k, (a, b) in enumerate(pairwise(reversed(p.SENSORS))):
        e = active[b][a][1]
        assert e == int(k == 0)
        bound = max(
            abs((x - q) ** 2 - x * x)
            for x in range(e - 4 * k, e + 4 * k + 1)
            for q in (0, 1, -3)
        )
        assert bound == (15, 33, 57)[k]
    iv = MPIntervalContext()
    iv.dps = 40
    h = p.transfer(iv)
    assert all(x > y for x, y in zip(h, (0.49916, 0.24755, 0.12081), strict=True))
    assert 4 * h[0] * h[1] * h[2] > iv.mpf("0.0597")
    assert 4 * iv.fprod(x - iv.mpf("0.01") for x in h) > iv.mpf("0.0515")
    rates = p.example(active, charge)
    assert all(x > y for x, y in zip(np.diag(rates[:, 2::-1]).tolist(), h, strict=True))
    np.testing.assert_allclose(
        rates,
        [
            [0, 0, 0.499789, 0.500211, 0],
            [0, 0.249785, 0.250004, 0.500211, 0],
            [0.124765, 0.125020, 0.588280, 0.161935, 0],
        ],
        rtol=0,
        atol=5.1e-7,
    )
