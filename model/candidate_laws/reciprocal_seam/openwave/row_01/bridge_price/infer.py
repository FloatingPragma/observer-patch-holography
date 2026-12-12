"""Charge shares from two changes of populations and prices. No phase parameters."""

from fractions import Fraction as F
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def sub(a, b):
    return tuple(i - j for i, j in zip(a, b, strict=True))


def minor(x, y, err):
    a, b = x
    c, d = y
    return a * d - b * c, err * (abs(a) + abs(b) + abs(c) + abs(d)) + 2 * err**2


def infer(bank, error=1, closing=False):
    """Return None when the data allow zero determinant or an unseen parent."""
    if error < 0:
        raise ValueError("negative reporting error")
    ref, off, first, second = bank
    p, r, h = (first, second, ref) if closing else (off, first, second)
    origin = off if closing else ref
    u, v, price = tuple(zip(sub(p, origin), sub(r, origin), strict=True))
    D, eD = minor(u, v, 2 * error)
    A, eA = minor(price, v, 2 * error)
    B, eB = minor(u, price, 2 * error)
    T = A + B
    eT = eA + eB
    if abs(D) <= eD or abs(T) <= eT:
        return None
    t = F(A, T)
    radius = (eA + abs(t) * eT) / (abs(T) - eT)
    x, y, z = sub(h, origin)
    residual = abs(F(x * A + y * B, D) - z)
    # Clear the denominator to check consistency with the omitted price.
    tolerance = (
        abs(x) * eA
        + abs(y) * eB
        + abs(z) * eD
        + 2 * error * (abs(A) + abs(B) + abs(D) + eA + eB + eD)
    )
    return dict(
        share=t,
        radius=radius,
        determinant=D,
        gain_parent=F(T, D),
        error=residual,
        consistent=abs(x * A + y * B - z * D) <= tolerance,
    )


def assess(data):
    scale = data["unit"]
    for closing in (False, True):
        answers = [
            infer(row[age], closing=closing)
            for row in data["rows"]
            for age in ("base", "late")
        ]
        assert all(a and a["consistent"] for a in answers)
        bounds = [abs(a["share"]) + a["radius"] for a in answers]
        print(
            "closing" if closing else "withhold",
            len(answers),
            "minimum |det|",
            min(abs(a["determinant"]) for a in answers) / scale**2,
            "max |share| upper bound",
            float(max(bounds)),
            "max omitted error",
            float(max(a["error"] for a in answers) / scale),
        )
    for row in data["controls"]:
        a = infer(row["base"])
        print("control", row["split"], float(a["share"]) if a else "unresolved")


if __name__ == "__main__":
    assess(json.loads((HERE / "readings.json").read_text()))
