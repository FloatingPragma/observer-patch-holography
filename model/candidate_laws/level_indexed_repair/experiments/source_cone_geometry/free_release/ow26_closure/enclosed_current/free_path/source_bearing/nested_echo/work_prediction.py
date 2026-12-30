"""Independent round-trip ratio target from the previously purchased source rulers."""

from fractions import Fraction
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
measures = run_path(str(HERE.parent / "read.py"))
purchases = measures["FORK"]["load"](HERE.parent / "bids.json.gz")["202/1477"]


def squared_ranges(arm):
    sites = (9, 18, 35)
    bid = measures["FORK"]["BUDGET"]
    paid = {
        u: measures["WORK"]["debit_totals"](purchases, purchases["ruler"][arm][str(u)], u, bid)
        for u in sites
    }
    return tuple(
        Fraction(paid[i][i] + paid[j][j] - paid[i][j] - paid[j][i], 3 * bid)
        for i, j in zip(sites[:-1], sites[1:], strict=True)
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    paths, _ = measures["FORK"]["flights"]()
    assert paths["202/1477", 96, 9, 5][:5] == [9, 18, 35, 18, 9]
    for source in ("blank", "0/96", "5/96"):
        a, b = squared_ranges(source)
        if source == "blank":
            assert (a, b) == (Fraction(791, 1152), Fraction(761, 1152))
        else:
            assert (a, b) == (Fraction(263, 384), Fraction(127, 192))
        print(source, a, b, "prompt outer/inner ratio", 1 + sqrt(a / b))
