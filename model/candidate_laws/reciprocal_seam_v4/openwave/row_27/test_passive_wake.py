"""Reachability of an untouched integral receiver and independent field algebra."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
import json
from math import pi, hypot, sin

import numpy as np

from . import passive_wake as pw


def lap(g, e):
    out = defaultdict(F)
    for bd, area in zip(g.boundary, g.area, strict=True):
        value = sum((e[t] for t in bd), F()) / (9 * area)
        for t in bd:
            out[t] += value
            out[t[::-1]] -= value
    return out


def test_earliest_possible_disjoint_reader():
    # Grant every sign, even when its inventories or resonances may be impossible.
    p, d, _ = pw.iw.setup()
    h = p.faces["homes"]
    order = pw.fr.pw.ORDER
    links = {
        order[i] + order[j]: (h[order[i]], h[order[j]]) for i, j, *_ in p.reg["edges"]
    }
    signals = {}
    for name, t in links.items():
        assert all(d[p.chart.index[k]] <= 1 for k in (t, t[::-1]))
        a = lap(p.chart, defaultdict(F, {t: F(4), t[::-1]: F(-4)}))
        b = lap(p.chart, a)
        c = lap(p.chart, b)
        for dest, key in links.items():
            x, y, z = a[key], b[key], c[key]
            signals[name, dest] = (-x, -3 * x + y, -6 * x + 5 * y - z)
    trials = 0
    hits = []
    for n in range(1, 5):
        for names in combinations(links, n):
            for target in links:
                if len(set("".join(names) + target)) != 2 * n + 2:
                    continue
                for signs in product((-1, 1), repeat=n - 1):
                    trials += 1
                    for t in range(3):
                        e = sum(
                            j * signals[a, target][t]
                            for j, a in zip((1, *signs), names, strict=True)
                        )
                        if e and e.denominator == 1:
                            hits.append((t + 1, names, signs, target, e))
    assert trials == 472
    assert hits == [
        (3, ("GA", "CD", "EH"), (-1, 1), "BK", -2),
        (3, ("GA", "DL", "EF"), (-1, -1), "BK", -2),
    ]


def test_control_work_and_probe():
    observed = pw.report()
    saved = json.loads(pw.OUT.read_text())
    assert saved["parts"] == observed["parts"] == ["-760/729", "-824/729", "14/81"]
    assert sum(map(F, saved["parts"])) == -2
    assert saved["chart"] == observed["chart"] and tuple(saved["types"]) == pw.TYPES
    for idx, control in enumerate((False, True)):
        panel, labels, e, pairs, bk = pw.prepare(control)
        g = panel.chart
        assert set(bk).isdisjoint(set().union(*pairs))
        for x, y, _ in pw.CONTROL:
            bd = g.boundary[g.index[pw.iw.wave.link(x, y)]]
            assert set(bk).isdisjoint(set().union(*bd))
        # Direct measured contact work from the magnetic term, charge prices equal.
        for t, j in zip(pairs, (4, -4, 4), strict=True):
            pw.fr.outside.add(e, t, j)
        flux = [F()] * len(g.area)
        for _ in range(3):
            e, flux = pw.iw.wave.advance(g, e, flux)
        assert [e[t] for t in pairs] == [2, -2, 2]

        def z(t):
            i = g.index[t]
            return flux[i] / (3 * g.area[i])

        work = (
            sum(j * (z(t) - z(t[::-1])) for t, j in zip(pairs, (4, -4, 4), strict=True))
            / 108
        )
        assert work == [F(-335, 4374), F(227, 13122)][idx]
        for group, field in (("active", 0), ("parked", 2)):
            g0 = pi / 4
            delta = (1 - 2 * field) / 216
            w = hypot(g0, delta)
            hop = (g0 * sin(w) / w) ** 2
            for source in (observed, saved):
                row = source[group][idx]
                assert source["late_visits"] == 12800
                assert abs(row["K_late"] - (g0 * sin(12800 * w) / w) ** 2) < 1e-10
                assert F(row["work"]) == (work if group == "active" else 0)
                assert int(row["BK"][-1]) == field
                assert row["BK"] == saved[group][0]["BK"]
                assert row["GA_CD_EH"] == saved[group][idx]["GA_CD_EH"]
                np.testing.assert_allclose(
                    row["hop_odd_two"],
                    [hop, 0.5 - hop * delta / g0, (g0 * sin(2 * w) / w) ** 2],
                    atol=1e-13,
                    rtol=0,
                )
