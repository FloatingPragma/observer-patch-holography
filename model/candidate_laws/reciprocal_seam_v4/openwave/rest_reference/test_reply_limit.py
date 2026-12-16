"""Interval checks for one binary detector on serial two-turn releases."""

from math import comb

from flint import acb, acb_mat, arb, ctx

from . import reply_span as replies


def adj(a):
    return a.transpose().conjugate()


def trace(a):
    return sum(a[i, i] for i in range(3))


def setup_miss(field):
    # Seats 2,3,4. Remove the common phase of each turn, including parked links.
    g, d = arb.pi() / 4, arb(2 * field + 3) / 36
    a = (acb_mat([[g, -g, 0], [-g, g + d, 0], [0, 0, 0]]) * acb(0, -1)).exp()
    b = (acb_mat([[0, 0, 0], [0, g + d, -g], [0, -g, g]]) * acb(0, -1)).exp()
    f = b * a
    unit = acb_mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    miss = acb_mat([[1, 0, 0], [0, 1, 0], [0, 0, 0]])
    z = f[2, 2] - trace(f) / 3
    h = f * (acb(0, 1) * z.conjugate() / abs(z))
    x = (h + adj(h)) / 2
    x -= unit * (trace(x) / 3)
    assert abs(x[2, 2]) < arb("1e-40")
    plus = miss / 2 + miss * x * miss * arb(".75")
    return f, miss, plus, miss - plus


def fixed_pairs(field, f, plus, minus):
    """Condition on a launch MISS. Count subsequent HITs in 49//k trials."""
    a, b = plus, minus
    for k in range(1, 50):
        a, b = f * a * adj(f), f * b * adj(f)
        x, y = a[2, 2].real, b[2, 2].real
        n = 49 // k
        success = arb(0)
        for hits in range(n + 1):
            u, v = (p**hits * (1 - p) ** (n - hits) for p in (x, y))
            success += comb(n, hits) * (u + v + abs(u - v)) / 4
            if k == 4:
                assert u > v if hits < 6 else v > u
        if k != 4:
            assert success < arb(".718")
            continue
        target = arb(".86452035" if field == -1 else ".84614962")
        assert abs(success - target) < arb("5e-9")
        # Confirm sign and joint versus conditional rate on the native guide.
        left, right = replies.guide(field)[1]
        sweep = right @ left
        for rho, p in zip(replies.launches(sweep), (x, y), strict=True):
            start_hit, miss_hit, miss_miss = replies.history(sweep, rho, (0, 4))
            assert abs(start_hit - 1 / 3) < 1e-13
            assert abs(miss_hit - float(2 * p / 3)) < 1e-13
            assert abs(miss_miss - float(2 * (1 - p) / 3)) < 1e-13
        rate = ((x * y).sqrt() + ((1 - x) * (1 - y)).sqrt()).sqrt().sqrt()
    return rate


def test_all_prefixes_and_continuation():
    with ctx.workprec(192):
        for field, cap in ((-1, ".91743"), (0, ".89994")):
            f, miss, plus, minus = setup_miss(field)
            rate = fixed_pairs(field, f, plus, minus)
            floor = (1 - trace((plus - minus) * (plus - minus)).real / 2).sqrt()
            assert floor > arb(".936")
            for mask in range(64):
                a, b = plus, minus
                score, last = arb(0), 0
                for k in range(1, 7):
                    a, b = f * a * adj(f), f * b * adj(f)
                    if mask & (1 << (k - 1)):
                        score += (a[2, 2].real * b[2, 2].real).sqrt() / rate**k
                        a, b = miss * a * miss, miss * b * miss
                        last = k
                stop = score + (trace(a).real * trace(b).real).sqrt() / rate**last
                if mask in (0, 8):
                    # Exact by definition for no question or only sweep four.
                    assert abs(stop - 1) < arb("1e-40")
                else:
                    assert stop > arb("1.005")
                assert score + floor * trace(a + b).real / (2 * rate**7) > arb("1.004")
            assert (1 + (1 - rate**98).sqrt()) / 2 < arb(cap)
