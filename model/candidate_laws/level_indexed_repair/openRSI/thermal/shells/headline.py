"""Replay the service and test stationary comparisons with rational arithmetic."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "rate_transfer.py"))
S = R["S"]
D = S["DOORS"]
LEFT = {19, 21, 23, 3}
PLAN = json.loads((HERE / "PREREG.json").read_bytes())
DONORS = (3, 21, 10, 38)


def exposures():
    for x in PLAN["left"]:
        y = PLAN["total"] - x
        for h, k in ((0, 0), (x, 0), (0, y), (x, y)):
            for mode in PLAN["modes"]:
                yield [x, y, h, k, mode]


def regenerate(active, reverse, cmd, exposure):
    """Reconstruct the eight local tapes starting before the first admission."""
    x, y, h, k, mode = exposure
    batch = [
        u for u, n in zip(DONORS, (x - h, h, y - k, k), strict=True) for _ in range(n)
    ]
    hands = dict(zip(D, S["START"][cmd], strict=True))
    books = {u: bytearray() for u in D}
    extra = Counter(batch if mode < 0 else batch[::2])
    for step in range(10000):
        if step == mode:
            extra.update(batch[1::2])
        if step >= mode and not any(extra.values()):
            break
        transfers = []
        for u, row in D.items():
            if (u in LEFT) != active:
                continue
            for _ in range(min(extra[u], 3)):
                code = hands[u]
                hands[u] = (code + 1) % 3
                books[u].append(code)
                v = row[code]
                extra[u] -= 1
                if v:
                    transfers.append((u, v))
        for u, v in sorted(transfers, reverse=reverse):
            books[v].append(3 + S["SLOTS"][reverse, v].index(u))
            extra[v] += 1
        active = not active
    else:
        raise AssertionError("No clearance")
    return list(hands.values()), [w.hex() for w in books.values()]


def incoming(books, rev, u):
    return Counter(S["SLOTS"][rev, u][b - 3] for b in books[u] if b >= 3)


def sources(at8, at23):
    a, b = Q(at8.total(), 3), Q(at23.total(), 3)
    x, y = 6 * a - 8 * b / 3, 6 * b - 8 * a / 3
    c, d = (9 * a + 3 * b) / 8, (3 * a + 9 * b) / 8
    u, v = 3 * at8[21] - c, 3 * at23[38] - d
    return [x, y, u - v / 3, v - u / 3]


def observe(rev, words):
    books = {u: bytes.fromhex(w) for u, w in zip(D, words, strict=True)}
    x, y, h, k = sources(incoming(books, rev, 8), incoming(books, rev, 23))
    assert x + y == 1040
    z = (x - y) / 1040
    predicted = (
        156 + 60 * z,
        156 - 60 * z,
        234 - 45 * z + (3 * h + k) / 8,
        728 + 40 * z,
        728 - 40 * z,
    )
    n = {u: incoming(books, rev, u).total() for u in D}
    actual = n[19], n[40], n[38], n[38] + n[10], n[21] + n[3]
    assert actual == predicted
    # Alternative forecasts with the total price known. Check at every site.
    report = incoming(books, rev, 8)
    half = 312 + report[19]
    delta = Q(report[21] - report[3], 2)
    assert (half + delta, half - delta) == (n[38], n[10])
    assert 3 * (n[38] + n[10]) == 8 * n[19] + 6 * n[40]
    for relay, leaf, others in ((8, 19, (21, 3)), (23, 40, (38, 10))):
        assert n[relay] == 3 * n[leaf]
        assert all(incoming(books, rev, u)[relay] == n[leaf] for u in others)
    assert [len(books[u]) - 2 * n[u] for u in DONORS] == [x - h, h, y - k, k]
    return [x, y, h, k], actual


def det(a):
    return sum(
        a[0][j]
        * (
            a[1][(j + 1) % 3] * a[2][(j + 2) % 3]
            - a[1][(j + 2) % 3] * a[2][(j + 1) % 3]
        )
        for j in range(3)
    )


def minor(rows, items, power=1, last=3):
    return [[rows[k][i] ** power for i in (0, 1, last)] for k in items]


def relative_guard(a):
    # If a perturbed table is singular then ||inverse(a)*error||_inf >= 1.
    costs = []
    for j in range(3):
        s = 0
        for i in range(3):
            sub = [[a[r][c] for c in range(3) if c != j] for r in range(3) if r != i]
            s += abs(sub[0][0] * sub[1][1] - sub[0][1] * sub[1][0]) * sum(a[i])
        costs.append(s)
    return Q(abs(det(a)), max(costs))


def models():
    # Fixed gains at every station for both vacuum examples. Length unit a=1.
    edge = Q(4, 5)
    a0 = Q(5, 13)
    assert (1 + edge * a0) / (1 - edge * a0) == Q(17, 9)
    k = (36, 276, 648, 808)
    delta = (60, -60, 40, -40)
    b = tuple(Q(d, c) for d, c in zip(delta, k, strict=True))
    for slope in (2, 3):
        radius = [2 / (slope - v) for v in b]
        ratios = []
        for j in range(-4, 5):
            z = Q(j, 5)
            s = z + 2
            common = 1 + slope * s
            mass = s / common
            lapse = [1 - 2 * mass / r for r in radius]
            assert min(lapse) > 0
            assert [f * common * n for f, n in zip(lapse, k, strict=True)] == [
                156 + 60 * z,
                156 - 60 * z,
                728 + 40 * z,
                728 - 40 * z,
            ]
            ratios.append(lapse[0] / lapse[1])
            if j == 0:
                assert mass / radius[0] == {2: Q(1, 15), 3: Q(4, 21)}[slope]
                # At sine 1/5 the ray cannot turn before reaching the outer shell.
                assert radius[1] < radius[0] and lapse[1] > Q(1, 25)
                sine_ratio_sq = lapse[0] / lapse[1] * (radius[1] / radius[0]) ** 2
                assert (sine_ratio_sq < 1) == (slope == 2)
                print(
                    "slope",
                    slope,
                    "19 release times radius",
                    mass / radius[0],
                    "squared sine ratio",
                    sine_ratio_sq,
                )
        assert ratios[-1] / ratios[0] == Q(17, 9) ** 2
        masses = [(z + 2) / (1 + slope * (z + 2)) for z in (-Q(4, 5), Q(0), Q(4, 5))]
        assert (masses[1] - masses[0]) / (masses[2] - masses[1]) > Q(17, 9)


def alternatives():
    # The sign of M matters to the absolute lapse bound. These calibrations
    # have different gains but the same three normalized count functions.
    for sign, radii in (
        (1, [Q(52, 3), Q(52, 23), Q(364, 81)]),
        (-1, [Q(144, 23), Q(64, 3), Q(768, 101)]),
    ):
        base = 1 - sign
        seen = []
        for num in range(-4, 5):
            z = Q(num, 5)
            d2 = 1 + sign * z / 2
            mass = base + sign * z / d2
            if sign == -1:
                assert mass > 0 and radii[0] < radii[1]
            for r, slope in zip(radii, (Q(5, 13), -Q(5, 13), Q(5, 91)), strict=True):
                f2 = 1 - 2 * mass / r
                assert f2 > 0 and d2 * f2 == (1 - 2 * base / r) * (1 + slope * z)
                seen.append(f2)
        if sign == 1:
            assert min(seen) == Q(45, 91) > Q(81, 289)


def check():
    old = R["read"](
        HERE.parent / "pulses/records.json.gz",
        "196386d8e023be701743cd8c8db9069e82018f66969e969b2826a74fbf356363",
    )
    new = R["read"](
        HERE / "records.json.gz",
        "524cd66d2fde74619ebc322d0f2f0a3bbd6e9504af5a5c301a29a76c96b2619a",
    )
    assert (
        [r[0] for r in old]
        == [r[0] for r in new]
        == [[rev, 0, 0, cmd, 113, 118] for rev, cmd in product((False, True), (0, 1))]
    )
    total = 0
    tapes = set()
    totals = set()
    for original, (key, *rows) in zip(old, new, strict=True):
        rev, cmd = key[0], key[3]
        data = {}
        for program, _, hands, w in original[1:]:
            labels, readings = observe(rev, w)
            x = 1040 * program.count(3) // len(program)
            assert labels == [x, 1040 - x, 0, 0] and list(S["START"][cmd]) == hands
            assert data.setdefault((x, 0, 0), readings) == readings
        assert [r[0] for r in rows] == list(exposures())
        assert all(a[2] == b[2] for a, b in zip(rows[::2], rows[1::2], strict=True))
        # Infer the starting lane separately for each preparation.
        lanes = {False, True}
        for params, hands, words in rows:
            lanes = {
                side
                for side in lanes
                if regenerate(side, rev, cmd, params) == (hands, words)
            }
            assert lanes and hands == list(S["START"][cmd])
            labels, readings = observe(rev, words)
            assert labels == params[:4]
            x, y, h, k = labels
            tapes.add(tuple(words))
            totals.add(tuple(R["counts"](words)))
            assert data.setdefault((x, h, k), readings) == readings
            total += 1
        # Independent columns 19 and 40. The formula verified in observe
        # bounds the rank above by two on every exposure for the pair.
        for p in [(208, 520, 832), (104, 416, 936)]:
            samples = [(v, 0, 0) for v in p]
            assert not det(minor(data, samples))
            assert det(minor(data, samples, 2))
        control = [(104, 0, 0), (936, 0, 0), (936, 936, 0)]
        assert det(minor(data, control, last=2))
        assert not det(minor(data, control))
        print("priority, command, compatible starting lane", rev, cmd, sorted(lanes))
    print("fresh cases", total)
    assert total == 192
    assert (len(tapes), len(totals)) == (96, 24)
    alternatives()
    for name, matrix in [
        ("fixed receipt", minor(data, [(v, 0, 0) for v in (104, 520, 936)], 2)),
        ("shifted individual", minor(data, control, last=2)),
    ]:
        guard = relative_guard(matrix)
        assert guard == (Q(432, 128725) if name == "fixed receipt" else Q(624, 4391))
        print(name, "det", det(matrix), "relative guard", guard)
    models()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
