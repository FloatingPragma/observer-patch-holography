"""Single-train and held-out bearing tests from eight signed books. See BEARINGS.md."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

SCAN = run_path(str(Path(__file__).with_name("scan.py")))
FR = SCAN["FR"]
HEAD = FR["H"]
ROWS = {
    19: (24, 0),
    8: (72, 0),
    21: (27, 9),
    10: (55, 21),
    3: (21, 55),
    38: (9, 27),
    23: (0, 72),
    40: (0, 24),
}


def combine(i, x, y):
    a, b = ROWS[i]
    return F(a, 24) * x + F(b, 24) * y


def books():
    endpoints = SCAN["recorded"]()
    archive = []
    for key, *rows in FR["read"]():
        if key[3]:
            continue
        totals = []
        for row, ends in zip(rows, endpoints, strict=True):
            words = row[2][0]
            raw = {i: bytes.fromhex(w) for i, w in zip(HEAD["D"], words, strict=True)}
            receipts = {i: HEAD["incoming"](raw, key[0], i) for i in raw}
            n = {i: r.total() for i, r in receipts.items()}
            assert n == {i: combine(i, *ends) for i in ROWS}
            for sender, targets, count in [
                (8, (19, 21, 3), n[19]),
                (23, (40,), n[40]),
                (21, (38,), F(n[21], 3)),
                (38, (21,), F(n[38], 3)),
            ]:
                for receiver in targets:
                    door = HEAD["D"][sender].index(receiver)
                    assert (
                        raw[sender].count(door) == receipts[receiver][sender] == count
                    )
            totals.append(n)
        archive.append(totals)
    assert len(archive) == 2 and archive[0] == archive[1]
    return archive[0]


def factors(rows):
    a, b = rows[3], rows[7]
    assert [(n[19], n[40], n[21], n[3]) for n in (a, b)] == [
        (132, 180, 216, 528),
        (180, 132, 252, 460),
    ]
    for n, factor in [(a, F(5, 2)), (b, F(77, 23))]:
        assert F(55 * n[21], 9 * n[3]) == factor
    for i, z in [(3, F(36, 23)), (21, F(90, 77))]:
        assert F(a[i] * b[8], b[i] * a[8]) == z
    q = [F(n[19] * a[40], n[40] * a[19]) for n in rows]
    assert all(t < u for t, u in zip(q, q[1:]))
    assert q[0] == F(20, 33) and q[3] == 1 and q[10] == F(135, 44)
    assert F(a[21], a[38]) == F(6, 7) and F(b[21], b[38]) == F(7, 6)
    t1, t2 = F(a[40], a[19]) / q[-1], F(a[40], a[19]) / q[0]
    assert t1 == F(4, 9) and t2 == F(9, 4)
    bounds = tuple(
        F(a[21], a[38]) * combine(38, c, d) / combine(21, c, d)
        for c, d in [(1, 0), (1, t1), (1, t2), (0, 1)]
    )
    assert bounds == (F(2, 7), F(18, 31), F(62, 49), F(18, 7))
    for i, limits in [
        (3, (F(7, 32), F(409, 864), F(193, 128))),
        (21, (F(11, 16), F(341, 432), F(77, 64))),
    ]:
        h = [0, 1 / q[-1], 1 / q[0]]
        assert tuple(combine(i, a[19], a[40] * z) / a[i] for z in h) == limits


def control(rows, f19, f40):
    """Use f(r)=r for the two sharpness examples. Also test a repeated f value."""
    edge = rows[-1] if f19 < f40 else rows[0]
    c40 = f19 / f40 * F(edge[40], edge[19])
    c = {i: combine(i, 1, c40) for i in ROWS}
    f = {i: combine(i, f19, c40 * f40) / c[i] for i in ROWS}
    out = []
    for n in rows:
        h = c40 * F(n[19], n[40])
        m = (f19 - h * f40) / (1 - h)
        assert 0 <= m < min(f.values())
        assert (m == 0) == (n == edge)
        d2 = n[19] / (f19 - m)
        assert all(n[i] == d2 * c[i] * (f[i] - m) for i in ROWS)
        z = {i: (f[8] - m) / (f[i] - m) for i in ROWS}
        assert z[19] == 1 and z[23] == z[40] == h
        assert all(n[i] * z[i] == combine(i, n[19], n[40] * h) for i in ROWS)
        out.append(z)
    a, b = out[3], out[7]
    assert (a[3] - 1) == F(5, 2) * (a[21] - 1)
    assert (b[3] - 1) == F(77, 23) * (b[21] - 1)
    assert b[3] / a[3] == F(36, 23) and b[21] / a[21] == F(90, 77)
    link = a[38] / a[21]
    assert F(2, 7) < link < F(18, 31) or F(62, 49) < link < F(18, 7)
    assert b[38] / b[21] == F(49, 36) * link
    return a[3]


def main():
    rows = books()
    factors(rows)
    # Both permitted branches. A unit sine ratio and unit rate fail together.
    left = control(rows, F(1), F(2))
    right = control(rows, F(2), F(1))
    assert F(7, 32) < left < F(409, 864) < 1 < F(193, 128) < right
    assert (left, right) == (F(299, 864), F(179, 64))
    print("8 to 3 at 312, zero cosmological term, examples", left, right)

    # Equal f and unequal radii at 8 and 19. Use squared ratios throughout.
    x = F(1, 7)
    r8, r19, r40 = F(2), F(1), F(3, 2)
    f8, f19, f40 = (r - x * r**3 for r in (r8, r19, r40))
    assert f8 == f19 < f40 and 3 * x * r40**2 < 1
    control(rows, f19, f40)
    r2 = r8 / r19
    sine2 = (r8 / r19) ** 2 * r2
    assert sine2 == r2**3 == 8 and r2 == 2
    print("8 to 19, unequal radii, squared rate and sine ratios", r2, sine2)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
