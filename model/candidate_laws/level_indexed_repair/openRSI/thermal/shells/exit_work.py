"""Check the one-unit experiments and the radial rank in EXIT_WORK.md."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_exit_work.py"))
G = run_path(str(HERE / "contact_chart.py"))
DIGEST = "9065b1f6b1792bc19d82471f3f00bab4c0408b82f3c8fe52c1177e07d4d8acba"
CENTRES = (1338, 1116, 1580)
TOTALS = {
    1739: (34526, 29229, 38261),
    1574: (43173, 42458, 42221),
    1350: (6805, 8302, 4956),
    1852: (6998, 5421, 8654),
}
EXPECTED = {
    1739: (126, 105, 141),
    1574: (160, 157, 157),
    1350: (22, 25, 13),
    1852: (22, 13, 25),
}
LIMIT = {
    1739: (29001, -352043),
    1574: (30397, 0),
    1350: (1773, 128664),
    1852: (1773, -128664),
}


def independent(rows):
    """Lower bound over the rationals via elimination modulo a prime."""
    prime = 1009
    basis = {}
    for row in rows:
        for i in range(len(row)):
            x = row[i]
            if x % prime:
                if i not in basis:
                    inv = pow(x, -1, prime)
                    basis[i] = [(v * inv) % prime for v in row]
                    break
                row = [(u - x * v) % prime for u, v in zip(row, basis[i], strict=True)]
    return len(basis)


def radial(disk, links, xy, c):
    region = disk | {v for u in disk for v in links[u]}
    assert len(region) == 460
    r = {u: G["norm"](G["add"](xy[u], xy[c], -1)) for u in region}
    shells = sorted(set(r.values()))
    assert len(shells) == 64 and max(shells) == 192
    rows = set()
    for u in disk:
        eq = Counter({r[u]: 3})
        eq.subtract(r[v] for v in links[u])
        assert sum((169 - k) * v for k, v in eq.items()) == 3
        rows.add(tuple(eq[k] for k in shells))
    assert independent(sorted(rows)) == 63
    return {u: 169 - s for u, s in r.items()}


def prices(disk, links, region):
    """Certified intervals for the mean number of receipts, no chart costs."""
    unit = 10**9
    t = [0] * (max(region) + 1)
    steps = [(u, *links[u]) for u in sorted(disk)]
    for _ in range(2500):
        for u, x, y, z in steps:
            t[u] = unit + (t[x] + t[y] + t[z]) // 3
    # Use extrema of the actual drift for a maximum principle bound.
    drifts = [3 * t[u] - t[x] - t[y] - t[z] for u, x, y, z in steps]
    lo, hi = min(drifts), max(drifts)
    assert 0 < lo <= hi and hi - lo < 100
    return {u: (Fraction(3 * t[u], hi), Fraction(3 * t[u], lo)) for u in region}


def walk(record, u, doors, links, slots, terminal):
    """Verify both signs until the only mobile unit can no longer pay."""
    data = bytes.fromhex(record)
    chain = [u]
    for pay, receipt in zip(data[::2], data[1::2], strict=True):
        assert u not in terminal and pay % 8 == doors[u]
        v = links[u][pay % 8]
        assert receipt == pay - pay % 8 + 3 + slots[v].index(u)
        doors[u] = (doors[u] + 1) % 3
        u = v
        chain.append(u)
    assert u in terminal
    return chain


def balance(paid, links, doors, value):
    # Only the 0, 1 or 2 uncompensated payments at each worker.
    return sum(
        value[u] - value[links[u][(doors[u] + i) % 3]] - 1
        for u, m in paid.items()
        for i in range(m % 3)
    )


def original(start, serial, trials, links, slots, doors, empty, values):
    p = walk(serial, start, doors.copy(), links, slots, empty)
    assert len(p) - 1 == {1739: 21, 1574: 50, 1350: 0, 1852: 0}[start]
    assert p[-1] == (1852 if start == 1852 else 1350)
    paid = Counter(p[:-1])
    if start in (1739, 1574):
        name = "north" if start == 1739 else "inside"

        def issues(key):
            words = A["A"]["words"](trials, key, False)
            return Counter({u: sum(w % 8 < 3 for w in row) for u, row in words.items()})

        assert issues("low") + paid == issues(name)
    for val in values:
        assert min(val[u] for u in p) >= 0
        delta = len(p) - 1 + balance(paid, links, doors, val)
        assert val[p[-1]] + delta == val[start]


def trial(start, records, disk, links, slots, doors, val):
    rim = val.keys() - disk
    current = doors.copy()
    paid = Counter()
    terminal = Counter()
    assert len(records) == A["N"] == 256
    for text in records:
        p = walk(text, start, current, links, slots, rim)
        paid.update(p[:-1])
        terminal[p[-1]] += 1
    n = paid.total()
    # Decode without using the starting radius.
    score = (
        n
        + sum(val[v] * k for v, k in terminal.items())
        + balance(paid, links, doors, val)
    )
    assert score == 256 * val[start]
    return n, score // 256


def limits(tables):
    # Full turns do not enforce equal prices at equal radii.
    assert tables[0][1350][1] < 28 and tables[0][2784][0] > 34
    for u, (even, odd) in LIMIT.items():
        a, b, c = [tab[u] for tab in tables]
        for i, j in ((0, 1), (1, 0)):
            for v, k in ((a[i] - (b[j] + c[j]) / 2, even), (b[i] - c[j], odd)):
                assert abs(10000 * v - k) < Fraction(1, 2)


def check():
    assert __debug__
    assert sha256((HERE / "EXIT_PLAN.md").read_bytes()).hexdigest() == A["PLAN"]
    raw = decompress(A["PATH"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    _, links, hand, _, loads, menu, stored = A["A"]["load"]()
    disks, _ = A["LAB"]["regions"](links)
    xy, _ = G["chart"](links, 1338, 22)
    values = [radial(d, links, xy, c) for d, c in zip(disks, CENTRES, strict=True)]
    assert values[0][2784] == values[0][1350] == 22
    limits([prices(d, links, v) for d, v in zip(disks, values, strict=True)])
    assert sum(menu["low"].values()) == 186
    for u, name in ((1739, "north"), (1574, "inside")):
        assert Counter(menu["low"]) + Counter([u]) == Counter(menu[name])
    assert [rev for rev, _ in stored] == [False, True]
    for (rev, trials), (key, rows) in zip(stored, json.loads(raw), strict=True):
        assert key == rev and tuple(row[0] for row in rows) == A["STARTS"]
        slots = {
            u: sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        doors, empty = A["LAB"]["start"](links, hand, loads, trials, "low", False)
        for u, serial, experiments in rows:
            original(u, serial, trials, links, slots, doors, empty, values)
            results = [
                trial(u, r, d, links, slots, doors, v)
                for r, d, v in zip(experiments, disks, values, strict=True)
            ]
            counts, scores = zip(*results, strict=True)
            assert counts == TOTALS[u] and scores == EXPECTED[u]
            assert 2 * scores[0] - scores[1] - scores[2] == 6
            print(rev, u, counts, scores)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
