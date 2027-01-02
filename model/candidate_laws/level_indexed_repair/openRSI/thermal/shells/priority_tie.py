"""Check the 5401 tie and prove the spectral bounds. See PRIORITY_TIE.md."""

from fractions import Fraction as Q
from math import comb
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "sector_pairs.py"))
C = run_path(str(S["OBS"] / "three_clocks.py"))
R = C["READ"]


def lower(a, b, bound):
    # Bernstein coefficients on [0,1], with cos(theta)=2x-1.
    n = a + b
    pol = [[1] + [0] * n, [-1, 2] + [0] * (n - 1)]
    for _ in range(2, n + 1):
        s, t = pol[-2:]
        pol.append([4 * (t[i - 1] if i else 0) - 2 * t[i] - s[i] for i in range(n + 1)])
    c = [2 * sum(pol[k][i] for k in (a, b, n)) for i in range(n + 1)]
    c[0] += 3 - bound
    bern = [
        sum(c[j] * Q(comb(i, j), comb(n, j)) for j in range(i + 1))
        for i in range(n + 1)
    ]

    def visit(row, depth):
        if min(row) > 0:
            return 1
        assert depth > 0
        left, right = [], []
        while row:
            left.append(row[0])
            right.append(row[-1])
            row = [(x + y) / 2 for x, y in zip(row, row[1:])]
        return visit(left, depth - 1) + visit(right[::-1], depth - 1)

    return visit(bern, 20)


def test_rule():
    _, _, _, book = S["C"]["N"]["read"]()
    assert sum(book[4720][3:]) == 329
    paths = {p[0]: p for p in S["load"]("common_rates.json.gz", S["C"]["DIGEST"])}
    rows = {h: S["gaps"](p, book) for h, p in paths.items()}

    def times(h, price):
        return [S["dot"](x, price) for x in rows[h][:4]]

    def forecast(h, price, rev):
        a, b, c, d = times(h, price)
        return str(int(c * c > 5 * b * d)) + str(
            int(9 * a > 5 * b or (rev and 9 * a == 5 * b))
        )

    counts = [1] * 9
    sharp = S["lift"](1, 0)
    assert times(5401, counts) == [10, 18, 32, 38]
    assert times(3508, counts) == [10, 30, 40, 22]
    assert 17 * 20 - 21 * 11 == 109 and 20**2 < 5 * 15 * 11
    assert R["run"](5401, (), False)[4720] == R["run"](5401, (), True)[4720]
    for price in (counts, sharp):
        assert all(
            S["dot"](u, price) == S["dot"](v, price)
            for u, v in zip(
                S["gaps"](paths[4947], book, 5170)[:2],
                S["gaps"](paths[5172], book, 5170)[:2],
                strict=True,
            )
        )
    raw = R["data"]("paid_return.json.gz", R["W"]["DIGEST"])
    assert [rev for rev, _ in raw] == [False, True]
    for rev, trials in raw:
        obs = C["paid"](trials, rev)
        assert len(obs) == 43
        assert obs[5401] == ("01" if rev else "00")
        w = R["run"](5401, (7,), rev)[4720]
        payers = [R["slots"][4720][v - 3] for v in w if v >= 3]
        assert payers[4:6] == ([4941, 4505] if rev else [4505, 4941])
        assert {h for h in obs if forecast(h, counts, rev) != obs[h]} == set()
        assert {h for h in obs if forecast(h, sharp, rev) != obs[h]} == (
            set() if rev else {5401}
        )
        assert {h for h in obs if 9 * sum(rows[h][0]) == 5 * sum(rows[h][1])} == {5401}
    print("Counts 86/86. Least positive advances 85/86. Only 5401 requires a late tie.")


def check():
    test_rule()
    for a, b, v in [(5, 9, Q(21, 1000)), (1, 3, Q(4, 15))]:
        print(a, b, lower(a, b, v), "intervals, mean error above", v / 36)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
