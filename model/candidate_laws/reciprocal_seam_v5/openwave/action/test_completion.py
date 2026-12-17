"""Check the held tag prices and the entropy of every nonempty subregister."""

import json
from math import log

import pytest

from . import completion as c
from . import strict_price


def test_disjoint_detectors():
    r = c.report()
    saved = json.loads(c.OUT.read_bytes())
    for key in ("manifest", "by_region", "weaker_guard"):
        assert r[key] == saved[key]
    assert r["weaker_guard"] == [6144, 0, 1024, 1024]
    cal = json.loads(strict_price.OUT.read_bytes())["calibration"]
    g, chi = strict_price.decode(cal["sharp"], cal["strict"])

    def p(square):
        return strict_price.jump(g, chi, square)

    assert len(r["forks"]) == 5
    for row, old in zip(r["forks"], saved["forks"], strict=True):
        assert row["links"] == old["links"] and row["sites"] == old["sites"]
        assert row["hits"] == pytest.approx(old["hits"], rel=0, abs=1e-13)
        assert row["hits"] == pytest.approx([p(9) / 4, p(16) / 4], rel=0, abs=1e-13)
    for name, want in [
        ("same_label_hits", [p(1) / 4, 0]),
        ("guarded_hits", [p(16) / 4, p(9) / 8, p(16) / 8, p(9) / 4]),
        ("extra_at_9", 3 * p(7) / 32),
    ]:
        assert r[name] == pytest.approx(want, rel=0, abs=1e-13)
        assert r[name] == pytest.approx(saved[name], rel=0, abs=1e-13)


def test_region_slopes():
    tables = json.loads(c.OUT.read_bytes())["by_region"]
    for size, table in enumerate(tables, 1):
        assert sum(n * count for _, n, count in table) == 4096
        assert table[-1] == [1, 4096 // (2 ** (size + 1)), size * 2 ** (size - 1)]
        if size == 4:
            assert len(table) == 1
            continue
        assert table[0] == [0, 4096 * (4 - size) // (2 ** (size + 2)), 2**size]
        # Tangent adding one unit of mass to an active bin from an inactive bin.
        assert log(table[0][1] / table[1][1]) == pytest.approx(
            [log(1.5), 0, -log(2)][size - 1]
        )


def test_extra_exit_and_same_label_control():
    names, edges, _ = c.stress.panel()
    route = [edges[k] for k in (5, 6, 8, 9, 10)]
    sites = sorted({i for e in route for i in e})
    homes = [names[i] for i in sites]
    c.admit([c.stress.BASE + n for n in homes])
    path = [(sites.index(i), sites.index(j)) for i, j in route]
    region = {785, 1106, 1118, 1119}
    cut = [
        (k, int(homes[a] not in region))
        for k, (a, b) in enumerate(path)
        if (homes[a] in region) != (homes[b] in region)
    ]
    assert cut == [(1, 0), (3, 0)]  # contacts 6 and 9
    for marker in (5, 1):
        stocks = {785: 6, 796: 6, 1106: marker, 1107: 4, 1118: 6, 1119: 1}
        totals = c.Counter()
        hits = 0.0
        for x, f, t, w in c.opening([stocks[h] for h in homes], path):
            inside = sum(t[k][2 + i] == 1 for k, i in cut)
            both = t[4][2:4] == (1, 1)
            assert inside + both == 1
            a, b = path[4]
            assert (6 not in (x[a], x[b]) and x[a] != x[b]) == (both and marker == 5)
            totals[both] += w
            hits += (
                w
                * c.detector(
                    c.stress.BASE + homes[a], c.stress.BASE + homes[b], x[a], x[b], f[4]
                )
                / 16384
            )
        assert totals == {False: 12288, True: 4096}
        assert hits == pytest.approx(
            0.12476156632625 if marker == 5 else 0, rel=0, abs=1e-13
        )
