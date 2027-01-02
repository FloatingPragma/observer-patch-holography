"""One-station tidal and optical predictions conditional on the 104 instrument."""

from collections import Counter
from fractions import Fraction as Q
from itertools import accumulate, pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "price.py"))
T = P["T"]
E = P["E"]
DRIFT = "2be4536a8cd9b288ee3351a9095561adb0c37a3249ec0f25b4e6049087c730da"


def source():
    panel = T["load"](T["EX"] / "two_readings.json.gz", T["PANEL"])
    drives = T["load"](E["SKY"] / "drives.json.gz", T["DRIVES"])
    seen = Counter()
    for record, drive in zip(panel, drives, strict=True):
        if record[2] != record[3]:
            continue
        rev = int(record[0])
        words = T["decode"](record, drive[3])
        labels = E["read"](words[10])
        assert len(labels) == 185 and labels[0] not in labels[1:]
        cuts = P["cuts"](words)
        marks = [a for a, _, _ in cuts]
        assert marks == [0, 4, 4, 7, 10, 10, 13, 16, 16, 19]
        upper = cuts[1][2]
        assert (upper, cuts[7][1], cuts[8][1]) == (49 + rev, 150, 162)
        span = Q(3, 4) * (150 - upper) + Q(1, 2) * (162 - upper)
        price = span * Q(184, 185)
        assert price == Q((24334, 24104)[rev], 185)
        # Verify the limiting date construction on every cut and priority.
        for eps in (0, Q(1, 10)):
            offset = upper - 2 * eps
            gaps = {4: eps, 3: Q(77 - rev, 4), 0: 12 + eps}
            t = list(accumulate((gaps[b - a] for a, b in pairwise(marks)), initial=0))
            assert t[-1] == span + 4 * eps
            for date, (_, a, b) in zip(t, cuts, strict=True):
                assert a <= date + offset and (b == 186 or date + offset <= b)
                if eps:
                    assert a < date + offset and (b == 186 or date + offset < b)
        seen[rev] += 1
    assert seen == {0: 72, 1: 72}
    print("Funded at 10, ordinary and reversed", seen[0], seen[1])


def common_payer():
    data = P["W"]["R"]["read"](HERE / "drift.json.gz", DRIFT)
    assert [key for key, *_ in data] == [[r, 0, 0, 1, 113, 118] for r in (False, True)]
    checked = 0
    for key, *rows in data:
        unequal = [row for row in rows if row[0][1] != row[0][3]]
        expected = [[u, x, 10, 3 * x] for x in (40, 80, 160) for u in (3, 21)]
        assert [params for params, *_ in unequal] == expected
        for (u, x, _, y), _, (words, _) in unequal:
            books = P["B"]["P"]["decode"](words, key[0])
            n = {40: 29, 80: 57, 160: 114}[x]
            issues = [-v for v in books[23] if v < 0]
            assert issues == ([40, 10, 38] * n)[: 3 * n - int(x == 40)]
            assert [v for v in books[40] if v > 0] == [23] * n
            stock = 1 + y
            labels, cuts = [], []
            for peer in books[10]:
                # This decoder uses zero for an issue to the collector.
                stock += 1 if peer > 0 else -1
                assert stock >= 1
                if peer == 23:
                    cuts.append(len(labels))
                labels.append((stock, peer))
            assert stock == 1 and len(cuts) == n
            assert len({labels[i][0] for i in cuts}) == n
            assert len(set(labels)) == len(labels)
            a, steps = (5, 5) if u == 3 else ({40: 17, 80: 29, 160: 53}[x], 11)
            width = cuts[a - 1 + steps] - cuts[a - 1] + 1
            assert width == (54 if u == 3 else 100 + int(key[0]))
            floor = Q(916 if u == 3 else 829, 100)
            assert E["bound"](min(width, 100)) / steps > floor > Q(n - 1, n)
            checked += 1
    print("Unequal purchases, sparse and full readings", checked)


def geometry(r, m, lam):
    # Synthetic jets of f = F^2. Keep F squared where a root is unnecessary.
    f = 1 - 2 * m / r - lam * r**2
    df = 2 * m / r**2 - 2 * lam * r
    ddf = -4 * m / r**3 - 2 * lam
    assert f > 0
    radial, transverse = -ddf / 2, -df / (2 * r)
    mixed, tangent = -df / (2 * r), (1 - f) / r**2
    delta = radial - transverse
    assert delta == 3 * m / r**3
    assert radial + 2 * transverse == 3 * lam
    assert delta == (1 - f) / r**2 + df / (2 * r)
    for s2 in (0, Q(9, 25), 1):
        c2 = 1 - s2
        along = s2 * radial + c2 * transverse - mixed
        across = transverse - c2 * mixed - s2 * tangent
        assert along == -across == s2 * delta
    return f / r**2, df / 2, delta


def check():
    source()
    common_payer()
    # Same mass and radius, opposite signs of the single release.
    for i in (0, 1, 2):
        _, fall, delta = geometry(Q(1), Q(1, 16), Q(i, 16))
        assert fall == Q(1 - i, 16) and delta == Q(3, 16)
    # Same h and no initial fall, different shear.
    for r in (Q(1), Q(4, 5)):
        lam = (1 / r**2 - 1) / 3
        h2, fall, delta = geometry(r, lam * r**3, lam)
        assert h2 == 1 and fall == 0 and delta == (0 if r == 1 else Q(9, 16))
    print("Synthetic controls, three release signs and two equal-support collars")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
