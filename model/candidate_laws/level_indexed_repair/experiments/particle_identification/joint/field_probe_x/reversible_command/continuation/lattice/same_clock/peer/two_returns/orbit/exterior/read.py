"""What one exterior payee can distinguish before and after a local grant."""

from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path

ORBIT = run_path(str(Path(__file__).resolve().parents[1] / "read.py"))
TICKETS = tuple(product(range(8), range(2)))  # q at F, 3z at Y
MISSES = {
    662994: (1, 2, 3, 5, 6, 8, 9, 11, 12),
    1728332: (1, 3, 4, 6, 7, 9, 10, 12, 13),
}


def read_one(word, slot):
    """Use this payee's own receipts, including all the other doors."""
    empty, *groups = word.split(bytes(range(3)))
    assert not empty and len(groups) >= 105
    raw = tuple(groups[:104])
    assert all(set(g) <= {3, 4, 5} and len(set(g)) == len(g) for g in raw)
    return raw, tuple(3 + slot in g for g in raw)


def partition(raw, bits, width, size):
    """The short F-only prefix retains every distinction in groups 17–104."""
    classes = defaultdict(set)
    full = {}
    for q, z in TICKETS:
        r = (q + z) % 8
        prefix = bits[q, z][16 : 16 + width]
        classes[prefix].add(r)
        assert full.setdefault(prefix, raw[q, z][16:]) == raw[q, z][16:]
    assert len(set(full.values())) == len(classes) == size
    assert len({g[16 : 15 + width] for g in raw.values()}) == size - 1
    assert sum(map(len, classes.values())) == 8
    # Losing the transient leaves even and odd phase mixtures identical.
    late = [
        Counter(raw[q, z][24:] for q, z in TICKETS if (q + z) % 2 == parity)
        for parity in (0, 1)
    ]
    assert late[0] == late[1] and len(late[0]) == 4
    return list(classes.values())


def path_bound(free, grant):
    """An alternating path in the two partitions gives an exact inverse."""
    ends = sorted(next(iter(s)) for s in grant if len(s) == 1)
    assert len(ends) == 2
    path = [ends[0]]
    for i in range(7):
        (edge,) = [s for s in (free, grant)[i % 2] if path[-1] in s]
        (v,) = edge - {path[-1]}
        path.append(v)
    assert path[-1] == ends[1] and set(path) == set(range(8))

    # Express every event indicator on the path as a sum of two functions,
    # one on each observable partition. Their ranges bound total variation.
    for event in product(range(2), repeat=8):
        a, b = [], [0]
        for i in range(4):
            a.append(event[2 * i] - b[i])
            b.append(event[2 * i + 1] - a[i])
        assert max(a) - min(a) <= 3 and max(b) - min(b) <= 4
        for i, v in enumerate(event):
            assert v == a[i // 2] + b[(i + 1) // 2]

    # An exact control for the factor seven, in units of 1/7 probability.
    delta = dict(zip(path, (-1, 2, -2, 2, -2, 2, -2, 1), strict=True))
    assert sum(delta.values()) == 0 and sum(map(abs, delta.values())) == 14
    for blocks in (free, grant):
        assert sum(abs(sum(delta[r] for r in s)) for s in blocks) == 2
    return tuple(path)


def history(p, words, raw, bits):
    """Test the prefix classes through settlement, separately in each arm."""
    for arm in ("", "f", "auto"):
        by_opening = {}
        for q, z in TICKETS:
            key = q + z
            w = words[arm][q, z]
            assert bits[arm][q, z].index(False) + 1 == MISSES[p][key]
            assert by_opening.setdefault(key, w) == w
        assert len(set(by_opening.values())) == 9
    for ticket in TICKETS:
        assert raw[""][ticket][:16] == raw["f"][ticket][:16]
        assert raw[""][ticket][:21] == raw["auto"][ticket][:21]
    assert sorted(Counter(sum(t) for t in TICKETS).values()) == [1, 1] + [2] * 7


def feedback(raw, bits, signs):
    """Compare opposite-sign pools before any of the later FFYY commands."""
    hist = []
    for axis, arm in enumerate(("", "auto")):
        # Validate which preparations the books represent. Only the audit
        # uses F's signs. The distinguishing measurements below use P alone.
        for sign in (1, -1):
            rows = [r for r in signs[arm] if r[axis] == sign]
            assert len(rows) == 8
            assert [sum(r[k] == sign for r in rows) for k in range(3)] == [
                8 if k == axis else 2 for k in range(3)
            ]
        assert sum(r[1] == r[2] for r in signs[arm]) == (8, 4)[axis]
        assert sum(w[21] for w in bits[arm].values()) == (12, 14)[axis]
        assert sum(w[17:19] != w[21:23] for w in bits[arm].values()) == 4 * axis
        hist.append(Counter(g[:23] for g in raw[arm].values()))
    assert (hist[0] - hist[1]).total() == 4


def audit(lab, odd, auto):
    sites = lab["sites"]
    p, _, d, _, _, f, y = sites
    chart = {int(u): v for u, v in lab["chart"].items()}
    cycle = ORBIT["VERIFY"]["cycles"](chart, sites)
    words, signs = {}, {}
    raw, bits = {p: {}, d: {}}, {p: {}, d: {}}
    for arm, data in (("", lab), ("f", odd), ("auto", auto)):
        assert sites == data["sites"]
        words[arm], signs[arm] = {}, []
        for u in (p, d):
            raw[u][arm], bits[u][arm] = {}, {}
        for q, z in TICKETS:
            run = data["runs"][f"{z}{q}{arm}"]
            book = {int(u): bytes.fromhex(w) for u, w in run["words"].items()}
            words[arm][q, z] = book[p]
            sign, paid = ORBIT["read_f"](book[f], chart[f], p, d, y)
            assert sign == (-1) ** z
            assert paid[12:16] == tuple(cycle[(q + z + 2 * j) % 8] for j in range(4))
            fired = any(not paid[i][0] and not paid[i + 2][1] for i in (17, 18))
            ORBIT["VERIFY"]["replay"](chart, sites, run, q, z, arm, fired)
            signs[arm].append(ORBIT["questions"](sign, paid, 30)[:3])
            for i, u in enumerate((p, d)):
                g, b = read_one(book[u], chart[u][1].index(f))
                assert b == tuple(row[i] for row in paid)
                raw[u][arm][q, z], bits[u][arm][q, z] = g, b

    paths = {}
    for u in (p, d):
        g, b = raw[u], bits[u]
        free = partition(g[""], b[""], 3, 4)
        grant = partition(g["f"], b["f"], 5, 5)
        paths[u] = path_bound(free, grant)
        if u == p:
            history(p, words, g, b)
            feedback(g, b, signs)
    return paths


def check():
    archives = [ORBIT["archive"](name) for name in ("books", "odd", "feedback")]
    return tuple(audit(*labs) for labs in zip(*archives, strict=True))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
