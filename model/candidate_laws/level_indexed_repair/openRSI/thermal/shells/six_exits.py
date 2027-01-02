"""A six-shift receipt test and its exact finite counterpart. See SIX_EXITS.md."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
X = run_path(str(HERE / "exit_work.py"))
A = X["A"]
DIGEST = "fe916e70448cfa44bb0507c8642a41f6ef502faabcd0edaa76681416b1827845"
# Six times the excess in 256, then the counts at radius 15.
DATA = {
    1739: (5297, 2358, 2340, 2342),
    1574: (5446, 2645, 2627, 2633),
    1350: (-3807, 1186, 1168, 1234),
    1852: (-4606, 719, 701, 750),
}


def outside(disk, links):
    return {v for w in disk for v in links[w]} - disk


def geometry(links, disks, large):
    xy, _ = X["G"]["chart"](links, 1338, 22)
    assert len(large) == 547 and outside(large, links) <= xy.keys()
    assert set(X["CENTRES"] + A["CENTRES"]) == {
        v for w in links[1338] for v in links[w]
    }
    central = disks[0]
    pos = {xy[u]: u for u in central}
    prices = X["prices"](central, links, central | outside(central, links))
    for disk, c in zip(disks, X["CENTRES"] + A["CENTRES"], strict=True):
        moved = {u: pos[X["G"]["add"](xy[u], xy[c], -1)] for u in disk}
        assert set(moved.values()) == central and len(moved) == len(central)
        for u, v in moved.items():
            assert {moved[w] for w in links[u] if w in disk} == central.intersection(
                links[v]
            )
    for u in DATA:
        ring = set(A["arms"](u, links)[1][3:])
        assert set(links[u]) | ring <= large
        assert {
            X["G"]["add"](xy[u], xy[c], -1) for c in X["CENTRES"][1:] + A["CENTRES"]
        } == {xy[v] for v in ring}
        assert (set(links[u]) | ring <= central) == (u in (1739, 1574))
        for i in (0, 1):
            val = prices[u][i] - sum(prices[v][1 - i] for v in ring & central) / 6
            target = 300000 if u in (1739, 1574) else -215824
            assert abs(100000 * val - target) < Fraction(1, 2)


def read(plan, records, disk, links, slots, doors):
    terminal = outside(disk, links)
    current = doors.copy()
    counts = Counter()
    rim = Counter()
    for h, text in zip(plan, records, strict=True):
        assert h in disk
        chain = X["walk"](text, h, current, links, slots, terminal)
        counts.update(chain[1:])
        rim[chain[-1]] += 1
    assert rim.total() == len(plan)
    return counts, rim, current


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert sha256((HERE / "SIX_PLAN.md").read_bytes()).hexdigest() == A["SIX_PLAN"]
    raw = decompress(A["SIX_PATH"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    _, links, hand, _, loads, _, stored = A["A"]["load"]()
    smaller, _ = A["LAB"]["regions"](links)
    added, large = A["regions"](links)
    geometry(links, smaller + added, large)
    prior = decompress(A["PATH"].read_bytes())
    assert sha256(prior).hexdigest() == X["DIGEST"]
    for (rev, trials), (key, rows), (old, before) in zip(
        stored, json.loads(raw), json.loads(prior), strict=True
    ):
        assert key == old == rev and tuple(r[0] for r in rows) == A["STARTS"]
        slots = {
            u: sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        doors, _ = A["LAB"]["start"](links, hand, loads, trials, "low", False)
        for (u, serial, experiments), (v, _, early) in zip(rows, before, strict=True):
            assert u == v and not serial
            n = []
            for disk, files in zip(
                smaller + added, early + experiments[:4], strict=True
            ):
                plan = [u] * 256 if u in disk else []
                counts, _, _ = read(plan, files, disk, links, slots, doors)
                n.append(counts.total())
            assert 6 * n[0] - sum(n[1:]) == DATA[u][0]
            a, b, c, d = [
                read(plan, files, large, links, slots, doors)
                for plan, files in zip(
                    A["arms"](u, links), experiments[4:], strict=True
                )
            ]
            assert b == c and b[1:] == a[1:]
            excess = Counter({u: 3, **{w: 3 for w in links[u]}})
            excess.update(A["arms"](u, links)[1][3:])
            assert excess.total() == 18 and a[0] == b[0] + excess
            assert a[0] != d[0] + excess
            result = tuple(p[0].total() for p in (a, b, d))
            assert result == DATA[u][1:]
            print(rev, u, n, result)


if __name__ == "__main__":
    check()
