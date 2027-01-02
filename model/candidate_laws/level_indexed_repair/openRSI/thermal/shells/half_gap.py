"""Independent phase test on completed payouts. See HALF_GAP.md."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "relay_mark.py"))


def samples(opening, rev, menu, words, marks):
    books, past, intake, payout = R["replay_marks"](opening, rev, menu, words, marks)
    j = 0
    result = []
    count = 0
    for event, c in payout.items():
        size = c - count
        count = c
        group = books[23][event[1] - size : event[1]]
        if -40 not in group:
            continue
        j += 1
        if j in (1, 4, 7, 10):
            assert group[0] == -40
            result.append((c, past[event][0], size))
    assert [x[2] for x in result] == [1, 1, 2 - menu[-1], 1]
    assert [x[1] for x in result] == [0, 2, 5, 8]
    for t in (F(19, 20), F(77, 79)):
        D = 3 * (1 + t)
        beta = (3 + 2 * t) / D
        for theta in (F(0), F(155, 158), F(1)):
            dates = [
                (c - theta * (size - 1)) / 3 + t * mark for c, mark, size in result
            ]
            eps = (1 - menu[-1]) * (1 - theta) / (3 * D)
            assert [(z - dates[1]) / D for z in dates] == [-beta, 0, 1 + eps, 2]
    return result


def check():
    trials = 0
    for key, opening, *rows in R["A"]["read"]():
        assert key[1:] == [0, 0, 1, 113, 118]
        assert [menu for menu, *_ in rows] == [
            [21, n, 38, n, 10, e] for n in range(40, 121, 20) for e in (0, 1)
        ]
        for menu, words, marks in rows:
            samples(opening, key[0], menu, words, marks)
            trials += 1
    assert trials == 20
    # Test all integer residues, including the parity of g in each class.
    for t, beta, step in ((F(77, 79), F(391, 468), 936), (F(19, 20), F(98, 117), 117)):
        D = 3 * (1 + t)
        assert (3 + 2 * t) / D == beta
        assert [j for j in range(2 * step) if j * beta % 2 == 0] == [0, step]
        for j in range(2 * step):
            if j * beta % 2:
                assert abs((j * beta + 1) % 2 - 1) >= F(1, 468)
        if step == 936:
            assert (1 - F(155, 158)) / (3 * D) == F(1, 936)
            assert step * beta == 782 and step % 2 == 0
        else:
            for theta in (F(1), F(7, 10)):
                assert step * (1 - theta) / (3 * D) in (0, 2)
    # Exact constants in the error example.
    e = F(1, 10**8)
    alpha = F(1, 5000)
    assert 4 * e * (1 - e) < alpha**2 and 3 * alpha < F(1, 468)
    eta = F(1, 50)
    z = F(1, 100)
    assert 2 - F(22, 7) * (alpha + z) - 2 * eta > F(48, 25)
    assert 2 * eta == F(1, 25)
    print(trials, "matched records. Even step 936 and odd control 117.")
    print("Synthetic phase separations above 1.92 versus at most 0.04.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
