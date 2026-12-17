"""Exact rank, all 13 census exceptions, and terminal vacancy controls."""

import json
from collections import Counter

import numpy as np

from ..world import frames
from . import field_rank as r

DATA = json.loads(r.FILE.read_bytes())
V = np.array([tuple(p[1]) for p in DATA["exceptions"]], r.stream.ROW)


def determinant(points):
    a, b, c = points[1:] - points[0]
    return int(np.dot(a, np.cross(b, c)))


def test_full_population_and_screen():
    source = json.loads(r.sites.FILE.read_bytes())
    for key in ("manifest", "join", "isolated_sha256"):
        assert DATA[key] == source[key]
    axis = json.loads((r.stream.HERE / "axis.json").read_bytes())
    assert axis["joined_sha256"] == DATA["join"]
    total = Counter()
    single = Counter()
    for k, n, i in DATA["census"]:
        assert 0 <= i <= n
        total[k // 100] += n
        single[k] += i
    assert dict(total) == {10 * a + s: n for a, s, n, *_ in axis["rows"]}
    assert total.total() == 152773440 and single.total() == 2486794
    assert single.pop(7220) == 2486781
    assert Counter(r.stratum(V)) == +single and len(set(V["k"])) == 13
    for case in r.sites.cases():
        for g in (case, case["ext"]):
            v = np.array(list(map(tuple, g["opening"])), r.stream.ROW)
            assert np.all(r.stratum(v) == 7220)
            for j, x in enumerate(r.sites._charts(v)):
                assert np.all(x[:, 1] - (1 + j % 2) * x[:, 2] == r.PLANE[j])
    # Public field tables give opening count, X, four Y's, Z and charge.
    assert sum(g[2] for g in DATA["published_fields"]) == 896813
    xyz = list(r.sites._charts(V))
    assert [
        int(np.sum(x[:, 1] - (1 + j % 2) * x[:, 2] == r.PLANE[j]))
        for j, x in enumerate(xyz)
    ] == [4, 1, 2, 1]
    assert [row for g in DATA["published_fields"] for row in g[-1]] == [
        [V["c"][i], xyz[0][i, 0], *(x[i, 1] for x in xyz), xyz[0][i, 2], q]
        for i, q in ((0, 0), (8, 1))
    ]


def test_all_isolated_components_touching_exceptions():
    # Include every active exit, even if its other end has no unique placement.
    neighbours = {}
    for _, v, _, h, e, peers in DATA["exceptions"]:
        raw = bytes.fromhex(h)
        assert (v[4] & 3) == raw[0] and sum(
            e[:3][k] for k in range(3) if e[k] != -128
        ) == e[6] - e[5]
        if raw[1] == 2:
            continue
        neighbours[v[0]] = {}
        for k, (n, _, isolated, load) in enumerate(peers):
            active = int.from_bytes(raw[8 + 2 * k : 10 + 2 * k], "little") > 0
            assert active == (e[k] != -128)
            if active and load < 2:
                neighbours[v[0]][n] = isolated
    # No singleton link from a census exception to the large stratum.
    ok = {n for n, links in neighbours.items() if all(links.values())}
    for n, links in neighbours.items():
        for other, isolated in links.items():
            if isolated:
                assert neighbours[other][n]
    for _ in neighbours:
        ok = {n for n in ok if set(neighbours[n]) <= ok}
    assert ok == {1565594281, 1565594283, 1597150796}
    assert max(len(neighbours[n]) for n in ok) == 1
    assert [n for n in DATA["vacancy_path"] if not all(neighbours[n].values())] == [
        1565594284
    ]
    assert not neighbours[1565594284][1565594287]


def test_three_directions_and_copied_control():
    p = np.array(DATA["vacancy_rates"])
    for colour in (1, 2, 3):
        np.testing.assert_allclose(r.trial(DATA, colour), p, rtol=0, atol=2e-14)
    assert np.allclose(np.triu(p[1:, 2::-1], 1), 0, rtol=0, atol=1e-15)
    assert 4 * np.prod(np.diag(p[1:, 2::-1]) - 0.01) > 0.05
    idx = [list(V["k"]).index(n) for n in DATA["vacancy_path"]]
    for x in r.sites._charts(V):
        y = x[idx]
        assert determinant(y) == -4
        assert 0.06234 < abs(np.linalg.det((p[1:] - p[0]) @ (y - y[-1]))) < 0.06235
    copied = r.trial(DATA, copied=True)
    assert 0.2499 < copied[3, 1] < 0.25 and 0.5616 < p[3, 1] < 0.5618


def test_count_preserving_change_of_lift():
    # Half-unit shift in x3 for odd C counts on the slack subset, in doubled units.
    case = r.sites.cases()[2]
    t = 2 * np.array(case["t"])
    v = np.array(list(map(tuple, case["opening"])), r.stream.ROW)
    assert (
        np.all(r.stratum(v) == 7220) and np.all(v["c"] >= 3732) and np.all(v["b"] >= 6)
    )
    for j, xyz in enumerate(r.sites._charts(v)):
        m = 1 + j % 2
        assert determinant(xyz[:4]) == 0
        x = frames.recover(2 * xyz, t[:, 0], True, m)
        x[:, 3] -= v["c"].astype(int) % 2
        anchors = 2 * r.glue.ORIGINS
        if j >= 2:
            anchors[4:, 2] -= 3340
        for k, anchor in enumerate(anchors):
            u = x - anchor
            assert np.array_equal(abs(u).max(axis=1), t[:, k])
            a = frames.coordinates(u, m)
            assert np.array_equal(frames.recover(a, t[:, k], k < 4, m), u)
            assert determinant(a[:4]) == 16 * m
