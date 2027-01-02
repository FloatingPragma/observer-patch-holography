"""Exact joint-tariff control on C,D from the seven-trial panel."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def transfer(trials):
    # A fixed fit on C and D must price these nested intervals too.
    for ix, (a, b, c) in enumerate(
        (
            (139, 360, 274),
            (139, 360, 274),
            (136, 336, 244),
            (136, 336, 244),
            (136, 590, 430),
        ),
        1,
    ):
        _, start, *laps = trials[ix][0]
        f, g = [
            [0] + [k - start[1 - i] for _, raw in laps for k in raw[i]] for i in (0, 1)
        ]
        assert g[a] == 176 and f[b] == c
        r = len(laps[0][1][1])
        lo, hi = Q(102062072, 10**8), Q(102062073, 10**8)
        assert lo**2 < Q(25, 24) < hi**2
        rate = Q(101015254, 10**8) if r == 147 else lo
        assert rate**2 < Q(150, r)
        emin = (278 / hi - 268) / 3
        emax = (278 / lo - 268) / 3
        dmin = (142 - 8 * emax) / 43

        def elapsed(m, u, v, prices):
            return sum(
                prices[j % 3] if m[j] - m[j - 1] == 3 else 1
                for j in range(u + 1, v + 1)
            )

        outer = elapsed(f, 176, b, (3, 1, 1))
        inner = elapsed(g, a, c, (dmin, emin, 4)) * rate
        assert inner - outer > Q(3, 100)
    print("Joint fit rejected on each of rows 2 to 6, even with free origins.")


def check(directory=HERE):
    s = run_path(str(directory / "seven.py"))
    data = s["S"]["T"]["READ"](directory / "seven.json.gz", s["DIGEST"])
    assert [key for key, *_ in data] == [[r, 0, 0, 0, 113, 118] for r in (False, True)]
    lower, upper = Q(102062, 100000), Q(102063, 100000)
    assert lower**2 < Q(25, 24) < upper**2
    for key, *trials in data:
        transfer(trials)
        for ix, target, n, period in (
            (0, [520, 400, 97, 0, 0, 23], 150, 286),
            (6, [520, 406, 96, 0, 14, 4], 144, 278),
        ):
            grant, start, *laps = trials[ix][0]
            assert grant == target and start == [121, 122] and len(laps) == 104
            assert all(list(map(len, raw)) == [198, n] for _, raw in laps)
            f, g = [
                [0] + [k - start[1 - i] for _, raw in laps for k in raw[i]]
                for i in (0, 1)
            ]
            # After using z^2 = 25/24 every comparison is affine in z.
            for z in (lower, upper):
                x = 1 if ix == 0 else z
                x_over_z = 24 * z / 25 if ix == 0 else 1
                e = (278 * x_over_z - 268 * x) / 3
                d = (142 * x - 8 * e) / 43
                # e,d already include the conversion x. Force rational divisions.
                assert min(d, e) > 0
                assert 84 * x + 43 * d + 8 * e + 15 * 4 * x == 286 * x
                if ix:
                    assert 78 * x + 43 * d + 11 * e + 12 * 4 * x == 278

                def dates(mark, origin, unit, jumps, k):
                    t = [Q(0), origin]
                    for i in range(2, len(mark)):
                        step = jumps[i % 3] if mark[i] - mark[i - 1] == 3 else unit
                        assert step > 0
                        t.append(t[-1] + step)
                    for r in range(104):
                        assert (
                            r * period
                            < t[r * k + 1]
                            < t[(r + 1) * k]
                            < (r + 1) * period
                        )
                    for i in range(1, len(t) - k):
                        deficit = 2 if k == 198 and i <= 2 else 0
                        assert t[i + k] - t[i] == period - deficit
                    return t

                a = dates(f, Q(31, 12), 1, (3, 1, 1), 198)
                b = dates(g, Q(1, 4) * x, x, (d, e, 4 * x), n)
                assert all(a[i] - b[j] > Q(19, 100) for i, j in enumerate(f) if j > 0)
                assert all(b[i] - a[j] > Q(19, 100) for i, j in enumerate(g) if j > 0)
        print("Reversed", key[0], "C and D, 104 common periods, all paths.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
