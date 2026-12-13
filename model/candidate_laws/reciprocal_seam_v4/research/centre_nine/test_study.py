from collections import Counter
from fractions import Fraction as F
from itertools import product
import json

import networkx as nx
import pytest

from . import study as s


@pytest.fixture(scope="module")
def cameras():
    cuts = list(s.sources())
    rec = json.loads((s.camera.HERE / "record.json").read_bytes())
    owners = s.camera.camera.load_camera()
    return [
        (owners, layout["sites"] + [layout["probe"]], s.tree(*cut))
        for layout, cut in zip(rec["layouts"], cuts, strict=True)
    ]


def test_camera_ceilings(cameras):
    for i, (owners, sites, (_, budget, costs, breaks)) in enumerate(cameras):
        assert budget == (11, 10)[i]
        assert costs == ({9: 9, 11: 9, 12: 9}, {8: 6, 10: 15, 12: 6})[i]
        assert breaks[()] == (18, 6)[i]
        f = s.floors(owners, sites)
        assert Counter(f.values()) == {2: 1, 3: 4, 4: 7, 5: 8, 6: 5, 7: 2}
        assert s.bounds(f, 4)[:2] == (12, F(23662, 4047))
        assert s.bounds(f, 5)[:2] == (20, 7)
        assert s.bounds(f, 6)[2] == F(38, 5)
        more = s.floors(owners, sites, True)
        assert all(more[w] <= f[w] for w in f)
        assert s.bounds(more, 4)[:2] == ((18, F(8527, 1279)), (12, F(23662, 4047)))[i]


def test_enrolled_escape(cameras):
    owners, sites, (arms, *_) = cameras[0]
    p, d = s.enrolled_route(owners, sites)
    assert p[:4] == [48006089, 48006045, 48006048, 48006047]
    assert p[-2:] == [48011639, 48011627] and d == [44, 45]
    # The second layout occupies the only outward continuation.
    second = cameras[1][1]
    assert p[3] in second
    assert set(s.camera.inventory(owners)[p[2]]) <= set(second)
    half = F(1, 2)
    assert s.read(arms[1]) == ({(0, 1): half, (49, 50): half}, 1)
    assert s.read(arms[1], relay=False) == ({(0, 1): half, (1, 2): half}, 1)
    assert s.read(arms[1], cap=8) == ({(0, 1): F(3, 4), (1, 3): F(1, 4)}, None)
    assert s.read([(c, b, k, abs(a)) for c, b, k, a in arms[1]])[1] == 0
    for arm in arms[1]:
        if arm[1]:
            pos, credit, f, z = s.run_pair(arm)
            assert z == (4,) + (0,) * 48 + (3,) and credit[-1] == 1
            assert f[0] == 2 and f[1:49] == (3,) * 48


def test_block_budgets_and_occupied_middle():
    for t, z, credit in product(range(1, 6), range(6), range(3)):
        c = s.Contact(t, 0, 0, 9, z, credit)
        x = s.full(c)
        weak = t >= 4
        assert z % 2 + credit * weak == x.z % 2 + x.credit * weak
        assert int(z % 3 != 0) + credit * (not weak) == int(x.z % 3 != 0) + x.credit * (
            not weak
        )
    # A colour can enter a vacancy on a third leg at the middle of a weak path.
    # The price is recovered from an occupied colour link here.
    x = s.full(s.Contact(1, 0, 1, 8, 2, 0))
    assert (x.left, x.right, x.z, x.credit) == (0, 1, 0, 1)
    for label in (4, 5):
        y = s.Contact(label, 1, 0, 9, 3, 1)
        assert s.full(y) == y and s.share(label, 1, 0, 1) == (0, 1)


def test_geometry_control():
    # Cubic-degree graph with a supported star and two joined three-site groups.
    g = nx.Graph(
        [(9, i) for i in (0, 1, 2)]
        + [(0, 1), (1, 2), (3, 4), (3, 5), (3, 6), (6, 7), (6, 8), (0, 4)]
    )
    assert max(dict(g.degree()).values()) == 3
    d = dict(nx.all_pairs_shortest_path_length(g))
    assert all(d[a][9] + d[b][c] <= 4 for a, b, c in s.POSITIONS)
    assert s.bounds({p: 4 for p in s.POSITIONS}, 4) == (27, 8, 8)
