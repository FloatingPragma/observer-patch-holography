"""Read the incremental response of the nested groups to independent exterior grants."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import log, prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
load = R["load"]
PRE = R["PRE"]
MASKS = 7, 11, 13, 15


def prepare(seed, source):
    prefix = load(HERE.parent / f"prior-{seed}.json.gz")
    last = {int(h): int(v, 16) for h, v in prefix.items()}
    for h, s in source.items():
        u = int(h)
        for w in bytes.fromhex(s):
            if w & 7 < 3:
                assert (w & 7) == ((last[u] & 7) + 1) % 3
                last[u] = w
            else:
                last[u] |= w & 248
    return last


def release(start, last, contacts, sink):
    # Exactly one surplus. The first payment follows the opening's last
    # ordinary issue. Every later payer is the preceding recipient.
    paid = last.copy()
    events = defaultdict(bytearray)
    u = start
    while u != sink:
        high = paid[u] & 248
        slot = ((paid[u] & 7) + 1) % 3
        paid[u] = high + slot
        events[u].append(paid[u])
        v, receipt = contacts[u][slot]
        if v != sink:
            events[v].append(high + receipt)
            paid[v] |= high
        u = v
    return {h: bytes(v) for h, v in events.items()}


def costs(words, homes, strip):
    rows = [tuple(w.get(h, b"") for h in homes) for w in words]
    if strip:
        drop = bytes(x & 7 for x in range(256))
        rows = [tuple(v.translate(drop) for v in row) for row in rows]
    sizes = Counter(rows)
    return len(sizes), prod(n**n for n in sizes.values())


def panel(seed, native):
    geo = load(R["CUT"] / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in geo["sites"].items()}
    sink = geo["sink"]
    cuts = list(run_path(str(R["CUT"] / "shared/measure.py"))["rims"](sites, sink))
    groups = [sorted(cuts[k][0]) for k in (6, 7, 8)]
    starts = sorted({v for _, v in cuts[8][1]})
    assert len(starts) == 40 and not set(starts).intersection(groups[2])
    contacts = {
        u: [
            (v, None if v == sink else 3 + sites[v]["priority"].index(u))
            for v in cfg["near"]
        ]
        for u, cfg in sites.items()
    }
    src = load(R["FRESH"] / "books.json.gz")[str(seed)]["arms"]
    stats = []
    counts = []
    assert set(native) == set(R["KEYS"])
    for key in R["KEYS"]:
        last = prepare(seed, src[key]["source"])
        books = [release(u, last, contacts, sink) for u in starts]
        assert {
            str(i): {str(h): v.hex() for h, v in w.items()}
            for i, w in zip(starts, books, strict=True)
        } == native[key]
        new = [
            tuple(costs(books, homes, strip) for homes in groups)
            for strip in (False, True)
        ]
        stats.append(new)
        counts.append(sum((sum(map(len, w.values())) + 1) // 2 for w in books))
    return stats, sum(counts)


def response(stats, direction):
    """exp(640 times the entropy derivative), one rational per cut."""
    assert sum(direction) == 0 and len(direction) == 16
    return tuple(
        prod(F(row[0][j][1]) ** -e for row, e in zip(stats, direction, strict=True))
        for j in range(3)
    )


def atanh_bound(t):
    # Enclose 2 atanh(t), 0 <= t <= 1/3, by 16 terms and a geometric tail.
    assert 0 <= t <= F(1, 3)
    lo = sum(2 * t**n / n for n in range(1, 32, 2))
    return lo, lo + 2 * t**33 / (33 * (1 - t * t))


def log_box(q):
    """Integer endpoints for 10^12 log(q) / 640, rounded outwards."""
    if q < 1:
        a, b = log_box(1 / q)
        return -b, -a
    n = q.numerator.bit_length() - q.denominator.bit_length()
    if q < 2**n:
        n -= 1
    h = q / 2**n
    assert 1 <= h < 2
    lo, hi = atanh_bound((h - 1) / (h + 1))
    a, b = atanh_bound(F(1, 3))
    return (lo + n * a) * 10**12 // 640, -((-(hi + n * b) * 10**12) // 640)


def cross(u, v):
    return tuple(u[i - 2] * v[i - 1] - u[i - 1] * v[i - 2] for i in range(3))


def check_plane(seed, cols):
    # Cross components and the determinant are multi-affine. Their extrema
    # on an interval box are attained at vertices, including rounded endpoints.
    vertices = [list(product(*(log_box(q) for q in col))) for col in cols]
    if seed in (1520, 1522):
        lo, hi = {1520: (-1993, -1992), 1522: (219, 220)}[seed]
        for u, v, w in product(*vertices[:3]):
            determinant = sum(x * y for x, y in zip(cross(u, v), w, strict=True))
            assert lo * 10**27 < determinant < hi * 10**27
    elif seed == 1524:
        a, b, c, d = cols
        assert a == b == (F(1, 4), F(1, 4), 1) and c == d
        assert c[1] > c[0] > 1 and c[2] > 1
        for x, y, z in vertices[2]:
            assert 17215 * z < 100000 * (y - x) < 17216 * z
    else:
        assert seed == 1525 and cols[1] == cols[2] == cols[3]
        for u, v in product(*vertices[:2]):
            x, y, z = cross(u, v)
            assert x > 0 and y < 0 and z < 0


def unchanged(v, bits):
    balance = Counter()
    for i, w in enumerate(v):
        balance[tuple((i >> b) & 1 for b in bits)] += w
    return not any(balance.values())


def witness(seed):
    if seed == 1524:
        # Broader follow-up. This changes some pairs, holding all single
        # frequencies and the entire distribution of total work fixed.
        v = [6, -6, -4, 5, -2, 1, 0, 0, 0, 0, -1, 0, 1, 0, 0, 0]
        assert not unchanged(v, (1, 2, 3))
    else:
        weights = {1520: (2, 0, 1, 0), 1522: (0, -1, 0, 1), 1525: (4, -3, 0, 0)}[seed]
        v = R["weights"]((*weights[:3], 0, weights[3]))
        assert unchanged(v, (1, 2, 3))
        assert all(unchanged(v, bits) for bits in combinations(range(4), 2))
    assert all(unchanged(v, [i]) for i in range(4))
    work = Counter()
    for i, w in enumerate(v):
        work[1 + (i >> 1).bit_count()] += w
    assert not any(work.values())
    return v


def donor_check(stats, cols):
    # Donor 0 -> 3 within each optional mask. The eight directions reduce
    # to two generators and the null, checked without evaluating logarithms.
    shifts = []
    for m in range(8):
        v = [int(i == 2 * m + 1) - int(i == 2 * m) for i in range(16)]
        shifts.append(response(stats, v))
    p, q = shifts[0], shifts[2]
    zero = (1, 1, 1)
    assert shifts == [p, zero, q, zero, q, zero, zero, zero]
    assert p == (4, 4, 1)
    assert tuple(b**2 / a for a, b in zip(p, q, strict=True)) == cols[2]


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    native = load(HERE / "all.json.gz")
    controls = load(HERE / "native.json.gz")
    assert set(controls) == {"1/0", "2/3"}
    assert all(native["1524"][k] == v for k, v in controls.items())
    assert set(map(int, native)) == set(PRE["SEEDS"])
    for seed, total in zip(PRE["SEEDS"], (250812, 439234, 431766, 132732), strict=True):
        stats, count = panel(seed, native[str(seed)])
        assert count == total
        assert all(full == plain for full, plain in stats)
        assert all(
            1 < row[0][0][0] < row[0][1][0] < row[0][2][0] <= 40 for row in stats
        )
        cols = []
        for mask in MASKS:
            v = R["SIGNS"][R["HIGH"].index(mask)]
            assert unchanged(v, (1, 2, 3))
            assert all(unchanged(v, bits) for bits in combinations(range(4), 2))
            cols.append(response(stats, v))
        check_plane(seed, cols)
        if seed == 1524:
            donor_check(stats, cols)
        v = witness(seed)
        x, y, z = response(stats, v)
        assert x >= 1 and y < 1 and z >= 1
        if seed == 1522:
            assert (x, y, z) == (1, F(156250000, 387420489), 1)
        if seed == 1524:
            assert (x, y, z) == (
                F(282429536481, 40000000000),
                F(285311670611, 455625000000),
                F(84375, 65536),
            )
        print(seed, count, v, [round(log(q) / 640, 10) for q in (x, y, z)], flush=True)


if __name__ == "__main__":
    check()
