"""Full-list strict birth forecast using only enrolled contacts and initial loads."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from . import lens_archive as a


def registration():
    raw = Path(__file__).with_name("interior_archive.json").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "c2a24a17e0f435fd40e644e2f9acf366783c1ebf8073d68d76abdd32d4af2243"
    )
    extra = json.loads(raw)
    assert extra["manifest"] == a.stream.PIN and extra["join"] == a.assess.HASH
    rows = a.records()
    rows.update({r[0]: r for r in extra["rows"]})
    view = a.ldc(rows)
    assert len(view["views"]) == 28 and len(rows) == 39
    loads = {k - a.BASE: m for k, m, *_ in view["rows"]}
    return rows, loads


def closure(rows):
    """Close the birth, the guard and the three panel crossings under prior visits."""
    done = set()

    def include(x, y):
        d = a.links(rows[x])[y]
        assert d and a.links(rows[y])[x] == d
        edge = (d, min(x, y), max(x, y))
        if edge in done:
            return
        done.add(edge)
        for u in (x, y):
            for v, t in a.links(rows[u]).items():
                if 0 < t < d:
                    include(u, v)

    for x, y in ((1114, 1117), (790, 1113), (785, 1106), (785, 796), (1106, 1107)):
        include(x, y)
    return sorted(done)


def forecast(loads, edges):
    """Double integer weight per contact, merging histories after the last use."""
    last = {h: d for d, x, y in edges for h in (x, y)}
    current = Counter({((), ()): 1})
    for d, x, y in edges:
        future = Counter()
        for (live, readings), weight in current.items():
            word = dict(live)
            incoming = word.pop(x, loads[x])
            r = word.pop(y, loads[y])
            if (x, y) == (790, 1113):
                assert incoming == 2 and r in (1, 2)
            if (x, y) == (1106, 1118):
                readings += (incoming, r)
            if (x, y) == (1106, 1107):
                readings += (incoming,)
            if (x, y) == (1114, 1161):
                readings += (r,)
            if (x, y) == (1114, 1117):
                assert r in (1, 2)
                readings += ((incoming, r) == (0, 2),)
            for bit in (0, 1):
                left = (incoming + r + bit) // 2
                out = word.copy()
                if last[x] > d:
                    out[x] = left
                if last[y] > d:
                    out[y] = incoming + r - left
                seen = readings
                if (x, y) == (790, 1113):
                    seen += (left == 1,)
                future[tuple(sorted(out.items())), seen] += weight
        current = future
    assert sum(current.values()) == 1 << len(edges)
    return {
        s: Fraction(w, 1 << len(edges)) for (live, s), w in current.items() if not live
    }


def test_full_primary_birth():
    rows, loads = registration()
    edges = closure(rows)
    assert len(edges) == 26 and edges[-2:] == [(41, 1114, 1161), (43, 1114, 1117)]
    # Shot zero saw two singles at 41, though other copies need not.
    assert bytes.fromhex(rows[1114][3])[4] & 15 == 5
    law = forecast(loads, edges)
    assert sum(p for k, p in law.items() if k[0]) == Fraction(1, 4)
    assert sum(law.values()) == 1
    for g, x, y, z in {k[:4] for k in law}:
        i = (x == 1) + (y == 1) - (z == 1)
        assert i in (0, 1)
        mass = sum(p for k, p in law.items() if k[:4] == (g, x, y, z))
        total = 0
        for h, weight in enumerate((65, 182, 9)):
            hit = law.get((g, x, y, z, h, True), 0)
            miss = law.get((g, x, y, z, h, False), 0)
            assert 256 * (hit + miss) == weight * mass
            assert 16 * hit == (3 - i) * (3, 1, 0)[h] * (hit + miss)
            total += hit
        assert 4096 * total == 377 * (3 - i) * mass
    assert sum(p for k, p in law.items() if k[-1]) == Fraction(1885, 8192)
    assert sum(p for k, p in law.items() if k[0] and k[-1]) == Fraction(4147, 65536)
