"""Read the even and odd complete-turn responses to 38 paid point cycles."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "read.py"))
HOMES = range(19)
WORKERS = range(38)
DOSE = 6480


def paid_turns():
    survey = PARENT["load"](PARENT["PRIOR"] / "receipts.json.gz")
    roster, opening, _ = PARENT["measured_chart"](survey["19"])
    cycles = PARENT["load"](HERE.parent / "receipts.json.gz")["cycles"]
    assert len(cycles) == len(WORKERS)
    turns = []
    for source, raw in enumerate(cycles):
        books = PARENT["unpack"](raw)
        hands, stocks, exits, _, total = PARENT["join"](
            books, roster, opening, dict.fromkeys(WORKERS, 1), {source: DOSE}
        )
        assert hands == opening and set(stocks.values()) == {1}
        assert sum(exits.values()) == DOSE
        row = []
        for receiver in WORKERS:
            book = books[receiver]
            paid = [sum(w % 8 == door for w in book) for door in range(3)]
            assert paid[0] == paid[1] == paid[2]
            row.append(paid[0])
        assert 3 * sum(row) == total
        turns.append(row)
    assert 3 * sum(map(sum, turns)) == 7_102_080
    near = [[v // 2 for v in roster[2 * i][0] if v != 40] for i in HOMES]
    return turns, near


def matrices(turns, near):
    odd, even = [], []
    for i in HOMES:
        plus, minus = turns[2 * i : 2 * i + 2]
        signed, unsigned = [], []
        for j in HOMES:
            p, n = plus[2 * j : 2 * j + 2]
            reversed_p, reversed_n = minus[2 * j : 2 * j + 2]
            assert (p, n) == (reversed_n, reversed_p)
            signed.append(p - n)
            unsigned.append(p + n)
        odd.append(signed)
        even.append(unsigned)
    for i in HOMES:
        for j in HOMES:
            assert odd[i][j] == odd[j][i] and even[i][j] == even[j][i] > 0
            impulse = DOSE * (i == j)
            assert 3 * odd[i][j] + sum(odd[k][j] for k in near[i]) == impulse
            assert 3 * even[i][j] - sum(even[k][j] for k in near[i]) == impulse
    return odd, even


def row_tests(odd, even):
    pair_signs = Counter(odd[i][j] > 0 for i, j in combinations(HOMES, 2))
    assert pair_signs == {True: 84, False: 87}
    triangles = Counter()
    for i, j, k in combinations(HOMES, 3):
        product = odd[i][j] * odd[j][k] * odd[k][i]
        assert product
        triangles[product > 0] += 1
    assert triangles == {True: 616, False: 353}
    assert all(odd[i][j] + 1531 > 0 for i, j in combinations(HOMES, 2))
    assert min(odd[i][j] for i, j in combinations(HOMES, 2)) == -1530

    entries = ((1, 3), (1, 6), (10, 3), (10, 6))
    m = [odd[i][j] for i, j in entries]
    u = [even[i][j] for i, j in entries]
    assert m == [-1480, -1480, -1470, 420] and u == [5076, 5076, 4320, 3456]
    assert m[0] * m[1] * m[2] * m[3] < 0 and min(map(abs, m)) == 420
    ratio = [Fraction(abs(a), b) for a, b in zip(m, u, strict=True)]
    cross = ratio[0] * ratio[3] / (ratio[1] * ratio[2])
    assert cross == Fraction(5, 14)

    # With an arbitrary offset in each source row, a common positive response
    # f(U) and nonzero source gain force 3,4,8 to have identical receiver gain.
    places = (3, 4, 8)
    assert [(even[0][j], odd[0][j]) for j in places] == [(4320, 400)] * 3
    assert odd[0][2] == -1480  # A zero source gain would make this row constant.
    ordering = [(even[1][j], odd[1][j]) for j in places]
    assert ordering == [(5076, -1480), (4212, 410), (3672, -130)]
    (u0, m0), (u1, m1), (u2, m2) = ordering
    assert u0 > u1 > u2 and m0 < m1 > m2
    assert (Fraction(m0 - m1, u0 - u1), Fraction(m1 - m2, u1 - u2)) == (
        Fraction(-35, 16),
        1,
    )
    return m, u, cross, triangles, ordering


def audit():
    turns, near = paid_turns()
    return row_tests(*matrices(turns, near))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    m, u, cross, triangles, order = audit()
    print(
        "All 38 restored 6480-grant cycles matched; both 19-home inverse identities hold."
    )
    print(f"Signed rectangle {m}; unsigned {u}; absolute cross-ratio {cross}.")
    print(
        f"Triangle products: {triangles[True]} positive, {triangles[False]} negative."
    )
    print(f"After the tied reference the held (unsigned, signed) pairs are {order}.")
