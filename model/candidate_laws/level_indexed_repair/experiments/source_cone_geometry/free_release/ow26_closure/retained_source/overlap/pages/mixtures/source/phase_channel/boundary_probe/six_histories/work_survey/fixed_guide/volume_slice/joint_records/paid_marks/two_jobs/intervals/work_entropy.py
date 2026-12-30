"""Recover four joint frequencies from three local work measurements and a control."""

from fractions import Fraction
from math import log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAID = run_path(str(HERE / "read.py"))
REPORT = run_path(str(HERE.parents[2] / "read.py"))
KEYS = ("00/11", "01/10", "10/01", "11/00")


def recover(both, left, right, total):
    return both, left - both, right - both, total - left - right + both


def main():
    jobs = PAID["JOBS"]["load"](HERE.parent / "jobs.json.gz")
    src, _, panel, original = REPORT["source"]["source_books"]()
    for width, specimens in jobs.items():
        instruments = {
            mode: PAID["paid_window"](specimens, KEYS, mode)
            for mode in ("EE", "EL", "LE", "LL")
        }
        assert tuple(REPORT["KEYS"]) == KEYS
        windows = REPORT["natural"](width, (src, panel, original))
        for name, counts in windows.items():
            n = sum(counts)
            if n == 0:
                continue
            bills = tuple(
                sum(c * value for c, value in zip(counts, row, strict=True))
                for row in instruments.values()
            )
            inferred = recover(*bills)
            assert inferred == tuple(counts) and bills[-1] == n
            if width != "5" or name not in ("ordinary 49-72", "early 49-72"):
                continue
            # Vary P00 upward at fixed single-writer marginals. Then P11
            # rises equally while P01 and P10 each fall by the same amount.
            a, b, c, d = inferred
            slope_exp = Fraction(b * c, a * d)
            assert (bills, slope_exp) == {
                "ordinary 49-72": ((1, 3, 4, 8), Fraction(3)),
                "early 49-72": ((2, 5, 3, 9), Fraction(1, 2)),
            }[name]
            # If the common four-state reference is diagonal, this ratio
            # sets the modular frequency on the 00 <- 10 matrix element.
            assert Fraction(a, c) == {
                "ordinary 49-72": Fraction(1, 3),
                "early 49-72": Fraction(2),
            }[name]
            entropy = -sum(k / n * log(k / n) for k in inferred)
            print(
                width,
                name,
                bills,
                inferred,
                f"{entropy:.8f} nats",
                "slope log",
                slope_exp,
            )
        # Each removed informative instrument leaves two specimens or
        # mixtures indistinguishable on the remaining instruments.
        for omitted, difference in (
            ("EE", (1, -1, -1, 1)),
            ("EL", (0, 1, 0, -1)),
            ("LE", (0, 0, 1, -1)),
        ):
            for mode, values in instruments.items():
                contrast = sum(x * y for x, y in zip(difference, values, strict=True))
                assert bool(contrast) == (mode == omitted)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
