"""Test reciprocal work legs against the circuit equations from the same purchases."""

from collections import Counter
from fractions import Fraction
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "payer_time.py"))
C, T, add = P["C"], P["T"], P["add"]
LOOPS = ((12, 5, 0, 3, 10, 25, 12), (27, 44, 69, 96, 71, 46, 27))


def length(u, v):
    return 0, min(u, v), max(u, v)


def alternating(loop):
    return {length(u, v): (-1)**j for j, (u, v) in enumerate(zip(loop, loop[1:]))}


def constraints(panels, variable):
    """Fixed contact offsets telescope. Keep handling and travel in distinct columns."""
    rows = []
    for panel in panels:
        for circuit in T["circuits"](panel):
            row = {}
            for (_, u, s, v, b, j), n in circuit.items():
                handling = (1, u, s, b, j) if variable else (1, u)
                add(row, {length(u, v): n, handling: n})
            if row:
                rows.append(row)
    basis = {}
    for row in sorted(rows, key=len):
        if T["residual"](row, basis):
            pivot = max(row)
            basis[pivot] = {e: Fraction(x, row[pivot]) for e, x in row.items()}
    # Every handling column sorts above every travel column. Rows with a travel
    # pivot therefore span all the constraints on lengths alone.
    rank = sum(key[0] == 0 for key in basis)
    forced = tuple(not T["residual"](alternating(loop), basis) for loop in LOOPS)
    return rank, forced


# Paired paths for the retrospective comparison between bids. Both start and
# finish at the same individual payments. Steps give payee and contact ordinal.
VIA_96 = (69, (44, 69, 1),
          [(96, 2), (69, 1), (44, 3), (69, 2)],
          [(44, 2), (27, 1), (44, 1), (69, 2)])
VIA_71 = (27, (12, 27, 1),
          [(46, 2), (71, 1), (46, 1), (27, 2)],
          [(44, 2), (27, 1), (46, 3), (27, 2)])


def compare_bids(chart, panels, path, other, larger):
    """Cancel even exit-dependent handling when the signed local past repeats."""
    buyer, start, left, right = path
    signatures = []
    for n in (6, 12):
        packet = panels[str(n)][str(buyer)]
        books = packet["books"]
        index = C["tickets"](chart, books)
        homes = set(start[:2]) | {v for v, _ in left+right}
        terms = {(a, b): k for a, b, k, _ in P["passages"](chart, books, homes, True)}
        history = [packet["purchase"][:2]]
        row = {}
        ends = []
        for sign, steps in ((1, left), (-1, right)):
            leg = start
            for v, ordinal in steps:
                u = leg[1]
                following = u, v, ordinal
                issue, _ = index[u, v][ordinal-1]
                prefix = bytes.fromhex(books[str(u)])[:issue+1]
                history.append((terms[leg, following], prefix))
                add(row, {length(u, v): sign})
                leg = following
            ends.append(leg)
        assert ends[0] == ends[1]
        assert row == {length(*other): 2, length(27, 44): -2}
        signatures.append(history)

        # Count issues directly at both ends on each separate purchase.
        def numerator(i, j):
            def issues(a, b):
                tape = panels[str(n)][str(a)]["books"][str(b)]
                return sum(op < 3 for op in bytes.fromhex(tape))
            return issues(i, i) + issues(j, j) - issues(i, j) - issues(j, i)

        assert numerator(27, 44) == 2*n
        assert numerator(*other) == (12 if n == 6 else larger)
    assert signatures[0] == signatures[1]


def short_proof(panel, n, chart):
    """Check three pairs of dated paths directly, without solving for any dates."""
    homes = set(LOOPS[1])
    if n == 6:
        homes.add(12)
    passages = {u: {(a, b) for a, b, _, _ in
                    P["passages"](chart, panel[str(u)]["books"], homes, True)}
                for u in ([27, 69] if n == 6 else [27])}
    row = {}

    def compare(buyer, start, left, right):
        # A step names the destination and the ordinal on that directed contact.
        ends = []
        for sign, steps in ((1, left), (-1, right)):
            leg = start
            for v, ordinal in steps:
                u = leg[1]
                following = u, v, ordinal
                assert (leg, following) in passages[buyer]
                add(row, {length(u, v): sign, (1, u): sign})
                leg = following
            ends.append(leg)
        assert ends[0] == ends[1]

    if n == 6:
        compare(27, (12, 27, 1), [(44, 2), (27, 1), (44, 3)],
                [(46, 2), (27, 1), (44, 3)])
        compare(27, (27, 44, 4), [(27, 2), (46, 4), (71, 2), (96, 1)],
                [(69, 2), (96, 1), (71, 1), (96, 1)])
        compare(*VIA_96)
    else:
        compare(27, (27, 46, 2), [(71, 1), (46, 1), (27, 2)],
                [(27, 1), (46, 3), (27, 2)])
        compare(27, (46, 27, 2), [(44, 4), (69, 2), (96, 1), (71, 1)],
                [(46, 4), (71, 2), (96, 1), (71, 1)])
        compare(27, (44, 27, 3), [(46, 7), (27, 4), (44, 8), (27, 4)],
                [(44, 7), (69, 4), (44, 2), (27, 4)])
    assert row == alternating(LOOPS[1])


def bounds(nums, n):
    """Enclose the absolute alternating sum and the least relative change."""
    if sorted(nums[::2]) == sorted(nums[1::2]):
        return (0, 0), (0, 0)
    scale = 10**12
    legs = [isqrt(x*scale**2//(3*n)) for x in nums]
    diff = abs(sum(legs[::2])-sum(legs[1::2]))
    total = sum(legs)
    # Three roundings of either sign. Each actual leg is < 1 unit above its floor.
    assert diff > 3
    return ((Fraction(diff-3, scale), Fraction(diff+3, scale)),
            (Fraction(diff-3, total+6), Fraction(diff+3, total)))


def prices(panel, n, chart, homes):
    panels, counts = [], {}
    for k, row in panel.items():
        u = int(k)
        assert row["purchase"][::2] == [u, n]
        books = row["books"]
        counts[u] = Counter()
        for address, raw in books.items():
            v = int(address)
            tape = bytes.fromhex(raw)
            issues = sum(i < 3 for i in tape)
            counts[u][v] = issues
            if v in homes:
                # Any payer retains a resident. Balance proves it started occupied too.
                assert issues > 0 and 2*issues == len(tape) + n*(v == u)
        panels.append(list(P["passages"](chart, books, homes, launch=True)))
    return counts, panels


def main():
    data = C["R"]["load"]("range_pulses.json.gz",
                         "aac2af329ea6427a07186d5a8d5053e20b9096693204add1808e1288d5c552f5")
    earlier = C["R"]["load"](C["OLD"] / "books.json.gz",
                            "1b866acd06789f07675babac1b8bc92810d663d87589d4cbf7885a428c80637e")
    chart = {}
    P["extend"](chart, data)
    homes = P["PANEL"] | {v for u in P["PANEL"] for v in chart[u][0]}
    for doors, _ in chart.values():
        doors[:] = [-1 if v == data["sink"] else v for v in doors]
    assert len(homes) == 23
    compare_bids(chart, data["panels"], VIA_96, (69, 96), 26)
    compare_bids(chart, data["panels"], VIA_71, (46, 71), 25)
    sites = set().union(*LOOPS)
    expected = {6: [[13, 11, 12, 13, 12, 11], [12, 10, 12, 13, 12, 11]],
                12: [[23, 23, 24, 23, 23, 24], [24, 24, 26, 24, 25, 23]]}
    for n in (6, 12, 97):
        panel = data["panels"][str(n)]
        assert set(map(int, panel)) == ({5, 46} if n == 97 else sites)
        counts, panels = prices(panel, n, chart, homes)
        assert constraints(panels, False) == (1 if n == 6 else 3, (n != 6, True))
        assert constraints(panels, True) == (3 if n == 97 else 0, (n == 97, n == 97))
        if n == 97:
            continue
        short_proof(panel, n, chart)
        old = earlier["prices"][str(n)]
        assert len(panel.keys() & old.keys()) == 5
        assert all(panel[k] == old[k] for k in panel.keys() & old.keys())
        for i, loop in enumerate(LOOPS):
            nums = [counts[u][u]+counts[v][v]-counts[u][v]-counts[v][u]
                    for u, v in zip(loop, loop[1:])]
            assert nums == expected[n][i] and min(nums) > 0
            error, relative = bounds(nums, n)
            assert all(round(x, 8) == round(y, 8) for x, y in (error, relative))
            print(n, loop, nums, round(float(error[0]), 8), round(float(relative[0]), 8))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
