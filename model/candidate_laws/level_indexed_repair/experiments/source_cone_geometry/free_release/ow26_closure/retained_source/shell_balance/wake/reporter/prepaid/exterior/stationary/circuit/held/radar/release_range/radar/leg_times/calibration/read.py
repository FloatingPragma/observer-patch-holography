"""Check the period tradeoff against the two complete parked radar orders."""

from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LEGS = run_path(str(HERE.parent / "read.py"))
RADAR = LEGS["reader"]


def orders():
    data = RADAR["load"](HERE.parents[1] / "books.json.gz")
    surveyed = RADAR["load"](HERE.parents[2] / "books.json.gz")["rows"]["B3/0/23"]
    copies = []
    for cut in (0, 2):
        trial = data["rows"]["B3/0/23"][cut]
        s = trial["shots"]["27/6/2/0/parked/coupon"]
        reflected = RADAR["observe"](s, 27, 23, data["roster"], data["sources"], "B3")
        assert reflected["preserved"] and reflected["paid_before"] == 0
        local, _, _ = RADAR["ordered"](s["words"], data["roster"])
        past = LEGS["chronology"](local)
        a, b = ([(h, t) for t in local[h] if t[1] == h] for h in (27, 20))
        assert len(past) == (42 if cut == 0 else 88)
        assert surveyed[cut]["survey"]["local"]["20"][1] == (1 if cut == 0 else 2)
        assert s["opening"]["27"][0] == 1
        # Compare each 20 receipt to every 27 receipt, using paths through all
        # stations. '<' means 27's receipt must be earlier.
        grid = [
            "".join("<" if e in past[f] else ">" if f in past[e] else "." for e in a)
            for f in b
        ]
        assert grid == (
            ["<>>"] * 3 if cut == 0 else ["<>>>>>", "<<<.>>", "<<<<>>", "<<<<>>"]
        )
        if cut == 0:
            assert a[0] in past[b[0]] and b[2] in past[a[1]]
        else:
            assert b[0] in past[a[1]] and a[3] in past[b[2]]
        copies.append((past, a, b))
    return copies


def witness(copies, A, B, same_unit=False):
    assert A >= 1 and B >= 1
    lower = F(1) if same_unit else 1 / B
    slack = A - 2 * lower
    assert slack > 0
    delta = min(F(1, 4), slack / 4)
    q = lower if same_unit else lower + delta
    if same_unit:
        assert A == B
    charts = [
        ([0, A, A + 1], [delta / 2, delta / 2 + q, delta / 2 + 2 * q]),
        (
            [0, 1, 2, 3, 3 + A, 4 + A],
            [1 - delta / 2, 2 + delta / 2, 3 + 3 * delta / 2, 3 + 3 * delta / 2 + q],
        ),
    ]
    for (past, a, b), (dates_a, dates_b) in zip(copies, charts, strict=True):
        dates = dict(zip(a, map(F, dates_a), strict=True))
        dates.update(zip(b, map(F, dates_b), strict=True))
        for clock, small, large in ((a, 1, A), (b, q, q * B)):
            assert all(
                small <= dates[j] - dates[i] <= large for i, j in pairwise(clock)
            )
        # Every fixed comparable pair, including the last receipt in each book.
        assert all(dates[i] < dates[j] for j in dates for i in past[j] if i in dates)
        LEGS["extend"](past, dates)


def width(epsilon):
    return (1 + epsilon) / (1 - epsilon)


def main():
    copies = orders()
    # Rational lower/upper bracket for the common fractional tolerance.
    below, above = F(171572875, 10**9), F(171572876, 10**9)
    assert width(below) ** 2 < 2 < width(above) ** 2
    witness(copies, width(above), width(above))
    # The same receipt grid checks either independently stable clock and a shared nominal period.
    edge = F(2) + F(1, 10**9)
    witness(copies, F(1), edge)
    witness(copies, edge, F(1))
    witness(copies, edge, edge, same_unit=True)
    assert width(F(1, 3)) == 2
    # An asymmetric witness far from the bound exercises the same construction.
    witness(copies, F(7, 5), F(3, 2))
    print(
        "42 and 88 strict endpoints verified. The relative mean interval changes by a factor greater than two."
    )
    print(
        "The sharp common fractional tolerance with independent nominal periods lies between "
        "17.1572875% and 17.1572876%; identical nominal periods require more than one third."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
