"""Check the two sign readings and exact variance from the respective trial records."""

from fractions import Fraction
import json
from math import log, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main():
    raw = json.loads((HERE / "pulse_exact.json").read_bytes())
    values = [
        sum(Fraction(row[j]) ** 2 for row in raw["shifts"].values()) / 4
        for j in range(2)
    ]
    assert values == [Fraction(raw[key]) for key in "AB"]
    ratio = values[1] / values[0]
    assert ratio == Fraction(raw["ratio"]) and ratio > Fraction(1, 2)
    print("Level 202 variance ratio", ratio, float(ratio))
    data = json.loads((HERE / "signs.json").read_bytes())["spatial_control"]
    radius = sqrt(2 * log(4 / 0.01) / data["shots"])
    assert abs(data["bound"] - radius) < 1e-12
    for row in data["cases"]:
        a, b, c, d = row["counts"]
        assert a + b + c + d == data["shots"]
        parity = (a - b - c + d) / data["shots"]
        assert parity == row["estimate"] and abs(parity - row["xx"]) < radius
        print("Level 2", row["masks"], parity, radius)
    first, second = data["cases"]
    assert abs(first["xx"] * 2 - second["xx"]) < 1e-14
    assert first["estimate"] + 2 * radius < second["estimate"]


if __name__ == "__main__":
    main()
