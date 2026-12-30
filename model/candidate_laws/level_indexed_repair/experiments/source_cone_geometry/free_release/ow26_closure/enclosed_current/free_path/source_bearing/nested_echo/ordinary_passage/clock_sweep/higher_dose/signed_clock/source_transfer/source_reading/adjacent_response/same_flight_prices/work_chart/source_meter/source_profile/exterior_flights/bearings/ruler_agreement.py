"""Sharp finite accuracy of a common multiplicative length calibration."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
BIDS = (3, 6, 12)


def worst_spread(books, cases, gains_fourth):
    """Maximum fourth power of calibrated longest / shortest range per link."""
    spreads = []
    for case in cases:
        for launch in R["FORECAST"]["JUNCTIONS"]:
            tables = [books[case, launch, n][1] for n in BIDS]
            for edge in tables[0]:
                if edge[0] >= edge[1]:
                    continue
                lengths_fourth = [g * table[edge]**2 for g, table in zip(gains_fourth, tables, strict=True)]
                spreads.append(max(lengths_fourth) / min(lengths_fourth))
    return max(spreads)


def run():
    books = R["run"]()
    first, second, replacement = R["FORECAST"]["CASES"]
    # W is a squared distance before instrument-specific gain calibration.
    def W(case, launch, n, edge):
        return books[case, launch, n][1][edge]

    assert (W(first,7,3,(5,7)), W(first,7,3,(5,16))) == (Q(10,9), Q(1))
    assert (W(first,7,6,(5,7)), W(first,7,6,(5,16))) == (Q(17,18), Q(19,18))
    inverse = W(first,7,12,(16,29)) / W(first,7,3,(16,29))
    assert inverse == Q(23,20)
    ratios = [W(case,52,3,(5,9)) / W(case,52,12,(5,9)) for case in (first,second)]
    assert ratios == [Q(8,5), Q(76,45)]
    # For a factor f around a common per-link length, each pair of readings
    # differs by at most f². Multiply the two opposite squared-range ratios:
    # unknown gains cancel and their product is bounded by f^8.
    for cases, lower, gains_fourth in (
        ((first,), ratios[0]*inverse, (1, Q(5,4), Q(32,23))),
        ((first,second,replacement), ratios[1]*inverse, (1, Q(5,4), Q(304,207))),
    ):
        # The geometric mean of the largest and smallest calibrated length
        # attains the minimax centre independently for every measured link.
        assert worst_spread(books, cases, gains_fourth) == lower
        print("Sharp common-length envelope factor", lower, "to the power 1/8 =", float(lower)**(1/8))
    transfer = worst_spread(books, (second,), (1, Q(5,4), Q(32,23)))
    assert transfer == Q(8303,4050)
    print("Calibration fixed on the first source and applied to the second:", float(transfer)**(1/8))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
