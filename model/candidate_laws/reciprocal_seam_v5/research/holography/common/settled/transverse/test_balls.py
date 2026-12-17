"""Integer checks of the contact, angular and projection controls."""

import json
from collections import defaultdict, deque
from fractions import Fraction as F

import numpy as np

from . import balls as b


def test_open_neighbourhoods():
    rows = b.rows()
    b.contacts(rows)
    for row in rows:
        # Include every reported active neighbour. Treat unresolved names as one.
        net = defaultdict(set)
        for home in row:
            i = int(home["index"])
            for p, t in zip(home["peer"], home["offer"]["rank"], strict=True):
                if t:
                    net[i].add(int(p))
                    net[int(p)].add(i)
        path = list(map(int, row["index"][b.ROUTE]))
        for rank, x in enumerate(path):
            depth = {x: 0}
            queue = deque([x])
            while queue:
                y = queue.popleft()
                for z in net[y] - depth.keys():
                    depth[z] = depth[y] + 1
                    queue.append(z)
            assert [depth[y] for y in path] == [abs(k - rank) for k in range(4)]
        assert not (net[path[0]] & net[path[1]])
        assert not (net[path[2]] & net[path[3]])


def test_projection_and_mask():
    rows = b.rows()
    q = rows.copy()
    q["field"] = -128
    q["offer"]["end"] = 255
    assert np.array_equal(b.contacts(rows), b.contacts(q))
    v, x = b.charts(q)
    for u, w in zip((v, x), b.charts(rows), strict=True):
        assert np.array_equal(u, w)
    direct = v[:, b.D, [0, 4]] - v[:, b.C, [0, 4]]
    select = np.all(direct == 3, axis=1) | np.all(direct == -3, axis=1)
    assert select.sum() == 86
    # Any affine quadratic metric realizing lengths 1,2,3 forces equal increments.
    step = x[:, select, b.D] - x[:, select, b.B]
    assert np.array_equal(x[:, select, b.D] - x[:, select, b.A], 2 * step)
    assert np.array_equal(x[:, select, b.D] - x[:, select, b.C], 3 * step)
    assert np.all(np.any(step != 0, axis=2))
    bad = (np.abs(v[:, b.D] - v[:, b.C]) == 3).all(axis=1) & ~select
    assert bad.sum() == 1 and np.all(np.diff(x[0, bad], axis=1) == 0)


def test_calibration():
    obj, table = b.analysis()
    assert json.dumps(obj, indent=2) + "\n" == (b.ROOT / "results.json").read_text()
    assert table == (b.ROOT / "forks.csv").read_text()
    assert obj["references"] == [1, 4, 75]
    assert [u["roster"] for u in obj["D_leaf_and_screen"]] == [17, 120]
    assert obj["held_basis_multiplicities"] == [[59, 0, 25]] * 2 + [[39, 20, 25]] * 2
    assert obj["maximum_common_unit_links"] == 654
    assert obj["all_links_unit_forks"] == 183
    groups = obj["length_forms"]
    assert [g["count"] for g in groups] == [640, 50, 36, 14, 7]
    for idx in (1, 2):
        assert (0, 0, 0, 0) in groups[idx]["length_forms"]
    assert (5, 0, -4, 0) in groups[4]["length_forms"]
    assert set(groups[3]["length_forms"]) == {(2, 0, -2, 0), (6, 4, -4, -2)}
    for x in (F(-1), F(-7, 8), F(-3, 4), F(-5, 8), F(-1, 2)):
        y, z = F(1, 2), F(3, 2) + 2 * x
        det = 1 + 2 * x * y * z - x * x - y * y - z * z
        assert det == -3 * (x + 1) * (x + F(1, 2))
        assert (det > 0) == (-1 < x < F(-1, 2))
        assert (det == F(3, 16)) == (x == F(-3, 4))
        for a, c, d, e in groups[3]["length_forms"]:
            assert a + x * c + y * d + z * e == 1
