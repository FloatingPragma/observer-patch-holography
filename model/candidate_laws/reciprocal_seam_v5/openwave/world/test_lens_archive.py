"""Miniature certificate for the full contact balls and two stopping rules."""

import json
from hashlib import sha256
from math import hypot, pi, sin

from . import lens_archive as a

LENS = {790, 796, 1106, 1112, 1113, 1114, 1115, 1117, 1118, 1119}


def test_four_balls_and_registration():
    assert (
        sha256(a.DATA.read_bytes()).hexdigest()
        == "3a9e3ea28adbb6106f6dcfe97fc8b82ec96a59e75db1bf72498cdff6cf8a9f4c"
    )
    rows = a.records()
    for home, rec in rows.items():
        raw = bytes.fromhex(rec[3])
        assert a.stress.law.LOADS[rec[4]] == raw[0]
        assert len(a.links(rec)) == 3
        for s, (peer, d) in enumerate(a.links(rec).items()):
            assert (d == 0) == (raw[s + 4] >> 4 == 3) == (rec[5][s] == -128)
            if peer in rows:
                assert a.links(rows[peer])[home] == d
                if d:
                    assert rec[5][s] == -rows[peer][5][rows[peer][2].index(home)]

    balls = {h: a.ball(lambda k: a.links(rows[k]), h, r) for h, r in a.RADII.items()}
    assert list(map(len, balls.values())) == [15, 16, 23, 26]
    assert set.union(*(set(v) for v in balls.values())) == set(rows)
    export = a.ldc(rows)
    assert len(export["views"]) == 28 and len(export["rows"]) == 37
    panel, _, _ = a.stress.panel()
    assert set(panel) == set(balls[1118])
    for key, _, versions, _, _ in export["rows"]:
        k = key - a.BASE
        assert (versions[0] <= 3) == (k in panel)
        if k in panel:
            assert versions[0] == balls[1118][k]

    survey = json.loads((a.DATA.parents[1] / "echo/survey.json").read_bytes())
    assert survey["sites"] == panel and survey["manifest"] == a.stream.PIN
    for h, dist in balls.items():
        if h != 1118:
            assert set(panel) & dist.keys() == LENS
        echo = survey["distance"][panel.index(h)]
        assert {k: d for k, d in zip(panel, echo, strict=True) if d <= a.RADII[h]} == {
            k: d for k, d in dist.items() if k in panel
        }

    cuts = {
        (x, y, d)
        for x in LENS
        for y, d in a.links(rows[x]).items()
        if d and y not in LENS
    }
    assert cuts == {
        (1106, 785, 8),
        (796, 785, 9),
        (1106, 1107, 16),
        (1114, 1161, 41),
        (1112, 788, 42),
        (796, 799, 35),
    }


def test_full_predecessors_and_stops():
    rows = a.records()
    panel = a.stress.panel()[-1]
    prior = a.predecessors(rows)
    for (d, x, y), k in zip(prior, [0, 3, 4, 5, 6, 8, 9, 10], strict=True):
        r = panel[k]
        assert (d, x, y) == (r["depth"], *[v - a.BASE for v in r["owners"]])
        for u, v, sign in [(x, y, 1), (y, x, -1)]:
            s = rows[u][2].index(v)
            assert rows[u][5][s] == sign * r["flux"]
            assert bytes.fromhex(rows[u][3])[4 + s] % 4 == r["incoming"][int(sign < 0)]
    assert a.predecessors(rows, True) == prior + [(20, 1117, 1119)]
    assert a.counts(rows) == {
        (3, (2, 1), 0, (6, 2)): 24,
        (3, (2, 1), 4, (2, 6)): 24,
        (2, (1, 1), 0, (5, 2)): 16,
    }
    late = a.counts(rows, True)
    assert sum(late.values()) == 64
    assert [(k, w) for k, w in late.items() if max(k[-1]) < 6] == [
        ((2, (1, 1), 0, (5, 2)), 8)
    ]
    # The actual positive colour at 1119 is 2. The isolated guide uses 1.
    w = hypot(pi / 4, 8 / 108)
    for tag in (1, 2):
        sector = a.stress.law.Sector([(1118, 1119)], {1118: 5, 1119: tag}, [0])
        hit = abs(sector.evolve(1)[sector.words.index((tag, 5))]) ** 2
        assert abs(hit - (pi * sin(w) / (4 * w)) ** 2) < 1e-13


def test_three_exterior_bits_decode_means_under_native_placement():
    bins = a.exterior_counts(a.records())
    assert sum(bins.values()) == 256
    residual = {}
    guard = ready = 0
    for (x, b, z, g, i), mass in bins.items():
        assert g * i == g * (b == 2)
        # Twice the score keeps the signed arithmetic exact.
        key = x, b, g, i
        residual[key] = residual.get(key, 0) + (4 * z - x - 2 * g) * mass
        guard += (4 * z - x) * mass
        ready += (4 * z - x) * (b == 2) * mass
    assert set(residual.values()) == {0}
    assert (guard, ready) == (128, 32)
    assert sum(m for (_, b, _, _, _), m in bins.items() if b == 2) == 32


def test_guard_reweighting_invisible_to_all_primary_crossings():
    rows = a.records()
    assert (
        max(a.links(rows[1113]).values()) == 7
        and max(a.links(rows[790]).values()) == 20
    )
    witnesses = {}
    for w, f, t, b, m in a.replay(rows, exterior=True):
        if t[5][3] != 2 or t[4][2] != 2 or any(v for j, v in enumerate(f) if j != 2):
            continue
        assert (w[790], w[1113]) == ((4, 6) if f[2] else (6, 4))
        assert (t[7][2:4] == (1, 1)) == (b == 2)
        k = (b, int(f[2] == 3))
        assert k not in witnesses
        witnesses[k] = (
            m,
            tuple(t[j] for j in (3, 4, 6)),
            {u: v for u, v in w.items() if u not in (790, 1113)},
        )
    assert {k: v[0] for k, v in witnesses.items()} == {
        (2, 1): 4,
        (2, 0): 8,
        (3, 1): 4,
        (3, 0): 8,
    }
    for b in (2, 3):
        assert witnesses[b, 1][1:] == witnesses[b, 0][1:]
