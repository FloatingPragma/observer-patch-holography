"""What can the eighth period be after a free refit? See REFIT_EIGHT.md."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
# Weight of date at 40 minus date at 19. Each summand is negative.
UPPER = {
    1: ((84, 52, 53), (198, 151, -53)),
    6: ((9, 7, 16), (168, 130, 27), (62, 36, -43)),
    8: ((167, 139, 34), (83, 58, -1), (198, 154, -33)),
}
LOWER = {
    1: ((84, 52, 8), (198, 151, -8)),
    5: ((194, 142, 12), (38, 24, -12)),
    6: ((9, 7, 10), (32, 21, -9), (44, 27, -1)),
    8: ((167, 139, 14), (83, 58, -2), (198, 154, -12)),
}
WEIGHTS = (
    (UPPER, {2: 27, 4: -79, 7: 25, 8: 1}),
    (LOWER, {2: 53, 4: -103, 7: 54, 8: -2}),
)


def counts(items, size):
    return tuple(items.count(i) for i in range(size))


def check(directory, orders, weights):
    s = run_path(str(directory / "six_cuts.py"))
    six = run_path(str(directory / "six_bits.py"))
    transfer = run_path(str(HERE / "transfer_eight.py"))
    panels = s["READ"](directory / "six_cuts.json.gz", s["DIGEST"])
    for rev, (key, *rows) in zip((False, True), panels, strict=True):
        assert key == [rev, 0, 0, 0, 113, 118]
        left = {}
        right = [0] * 13
        periods = [0] * 13
        for r, R in enumerate((150, 147, 147, 144, 144, 144, 144, 153), 1):
            row = rows[r - 1]
            if r <= 7:
                assert tuple(row[0]) == sorted(s["S"]["allocations"]())[r - 1]
            else:
                assert row[0] == [520, 381, 96, 6, 3, 34]
            assert s["verify"](row, rev) == (198, R)
            f, g = transfer["records"](row)
            slots = [k for k, _ in transfer["slots"](six, g)[2:]]
            assert slots == slots[:R] * 5 + slots[: R - 1]
            if r in weights:
                for k, value in enumerate(counts(slots[:R], 13)):
                    periods[k] += weights[r] * value
            if r not in orders:
                continue
            left[r] = [0] * 3
            assert sum(w for i, j, w in orders[r]) == 0
            for i, j, w in orders[r]:
                if j == R + 1:
                    assert i == 198 and w < 0
                elif w > 0:
                    assert f[i] == j
                else:
                    assert g[j] == i
                for k, value in enumerate(counts([h % 3 for h in range(2, i + 1)], 3)):
                    left[r][k] -= w * value
                for k, value in enumerate(counts(slots[: j - 1], 13)):
                    right[k] += w * value
        residual = [a - b for a, b in zip(right, periods, strict=True)]
        if orders is UPPER:
            assert left == {1: [2014] * 3, 6: [-700, -657, -657], 8: [335, 302, 302]}
            assert residual == [2, 6, 0, 0, 1, 1, 49, 0, 0, 0, 8, 0, 0]
        else:
            assert left == {
                1: [304] * 3,
                5: [-624] * 3,
                6: [74, 84, 84],
                8: [76, 64, 64],
            }
            assert residual == [0, 2, 0, 1, 0, 0, 25, 0, 0, 1, 2, 0, 0]
        y, z = Q(989949493, 10**9), Q(979795898, 10**9)
        assert y * y < Q(147, 150) and z * z > Q(144, 150)
        terms = []
        for h in range(3):
            cy = 66 * weights[2]
            cz = sum(left[r][h] for r in left if r in (5, 6)) + 66 * (
                weights[4] + weights[7]
            )
            assert cy > 0 > cz
            constant = left[1][h] + cy * y + cz * z
            slope = left[8][h] + 66 * weights[8]
            cost = 66 * sum(abs(weights[j]) for j in (2, 4, 7)) + sum(
                abs(left[r][h]) for r in left if r in (5, 6)
            )
            terms.append((constant - Q(184, 10**6) * cost, slope, cost))
            if orders is UPPER:
                assert slope > 0 and -constant / slope < Q(996908, 10**6)
            else:
                assert slope < 0 and -constant / slope > Q(101608, 10**5)
        bound = "below 0.996908" if orders is UPPER else "above 1.01608"
        print("Reversed", rev, "requires eighth period", bound)

        assert terms[1] == terms[2]
        assert [x[2] for x in terms[:2]] == (
            [9346, 9303] if orders is UPPER else [14558, 14568]
        )
        yield list(reversed(terms[:2]))


def verify(directory=HERE):
    a, b = [list(check(directory, orders, weights)) for orders, weights in WEIGHTS]
    assert len(a) == len(b) == 2
    for upper, lower in zip(a, b, strict=True):
        # Eliminate the eighth duration using the common weights on 19.
        c = [
            -lower[i][1] * upper[j][0] + upper[i][1] * lower[j][0]
            for i in (0, 1)
            for j in (0, 1)
        ]
        assert c[0] > 4 and c[1] + c[2] > 42 and c[3] > 220
    print(
        "Absolute period error must exceed 184 millionths on at least one earlier row."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify()
