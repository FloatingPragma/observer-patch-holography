"""Certify the three transverse sign inequalities with uncertain work lengths."""

from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RADIAL = next(p for p in HERE.parents if p.name == "radial_control")
BASE = run_path(str(RADIAL / "read.py"))
CAP = F(51, 4)
GRID = 10**12


@dataclass(frozen=True)
class Band:
    lo: F
    hi: F

    def __add__(self, other):
        return Band(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Band(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        endpoints = [p * q for p in (self.lo, self.hi) for q in (other.lo, other.hi)]
        return Band(min(endpoints), max(endpoints))

    def __truediv__(self, other):
        assert other.lo > 0
        return self * Band(1 / other.hi, 1 / other.lo)

    def root(self):
        assert self.lo > 0

        def floor(x):
            return isqrt(x.numerator * GRID**2 // x.denominator)

        return Band(F(floor(self.lo), GRID), F(floor(self.hi) + 1, GRID))


def transverse(ds, names, tol):
    p, y, f, o = names

    def d(a, b):
        return Band(ds[a, b] * (1 - tol) ** 2, ds[a, b] * (1 + tol) ** 2)

    def dot(a, b):
        if a == b:
            return d(y, a)
        return (d(y, a) + d(y, b) - d(a, b)) / Band(F(2), F(2))

    def perp(a, b):
        return dot(a, b) - dot(a, p) * dot(b, p) / d(y, p)

    f_norm = perp(f, f).root()
    ox = perp(f, o) / f_norm
    assert ox.lo > 0
    oy = (perp(o, o) - ox * ox).root()
    return f_norm, ox, oy


def measures(panel, dose):
    rig = panel["trials"]["ring"]
    purchases = {}
    for occupied in ("0", "1"):
        for jobs in ("0", "1", "2"):
            row = rig[occupied]["jobs"][jobs]
            survey = row["survey"]
            names = survey["members"]
            p, y, f, o = names
            assert (
                row["landed"] == ({"0": [f, p, o], "1": [p, o, f]}[occupied][int(jobs)])
            )
            readings = BASE["RAY"]["CAL"](
                {
                    "local": survey["local"],
                    "blank": survey["zero"],
                    "columns": {str(dose): survey["columns"][str(dose)]},
                },
                names,
                panel["roster"],
            )[dose]
            assert all(
                readings[a, b] == readings[b, a] > 0
                for a in names
                for b in names
                if a != b
            )
            purchases[occupied, int(jobs)] = (readings, names)
    return purchases


def certificate(purchases, tol):
    meas = {k: transverse(ds, members, tol) for k, (ds, members) in purchases.items()}
    assert meas["0", 0][0].lo > 0
    _, x1, y1 = meas["1", 1]
    fk = meas["1", 2][0]
    _, x2, y2 = meas["0", 2]
    allowance = x2 - y2 * x1 / y1
    gap = fk.lo - CAP * max(F(0), allowance.hi)
    required = None if allowance.hi <= 0 else fk.lo / allowance.hi
    return gap, required


def main():
    panels = BASE["M"]["load"](HERE.parent / "books.json.gz")
    assert set(panels) == {"14", "18"}
    for width, panel in panels.items():
        for dose in (96, 192):
            profiles = measures(panel, dose)
            for eps in (F(0), F(1, 1000), F(45, 10000)):
                gap, bound = certificate(profiles, eps)
                assert gap > 0
                if eps == F(1, 1000):
                    assert bound is None or bound > F(3278, 100)
                if eps == F(45, 10000):
                    assert bound is None or bound > F(12758, 1000)
                print(
                    width,
                    dose,
                    float(eps),
                    "gap",
                    float(gap),
                    "required ratio above",
                    float(bound) if bound is not None else "impossible at any ratio",
                )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
