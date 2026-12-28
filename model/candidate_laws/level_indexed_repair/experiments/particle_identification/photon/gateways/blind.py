"""Worst-case three-label prediction for one detector deprived of path reports."""

from fractions import Fraction
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from frames import (  # noqa: E402
    IDENTITY,
    SCALE,
    columns,
    literal,
    multiply,
    propagators,
    pulse,
    recorded_arms,
    rotations,
)


def increment(current, step):
    """Multiply by another quarter exposure and round to the same integer scale."""
    return {
        i: tuple(
            tuple((x + SCALE // 2) // SCALE for x in row)
            for row in multiply(step[i], m)
        )
        for i, m in current.items()
    }


def costs(left, right, ports):
    # Three columns only. The column vectors carry a denominator SCALE^3.
    def read(arms):
        return [(g, {i: matrix[i::13] for i in ports}) for g, matrix in arms]

    for (g, left_cols), (h, right_cols) in product(read(left), read(right)):
        first = total = 0
        for i in ports:
            for j in ports:
                if i != j:
                    cross = sum(x * y for x, y in zip(left_cols[i], right_cols[j])) ** 2
                    if i == 0:
                        first += cross
                    total += cross
        yield g == h, first, total


def bound(values, denominator, width, expected):
    center = Fraction(min(values), denominator)
    assert abs(center - Fraction(expected)) + width < Fraction(1, 10**6)
    print("minimum within 1e-6 of", expected)
    return center - width


def compare(arms, turns, series, target, ports, expected, width):
    # The link rotations, in a fixed product order, remain fixed for all six exposures.
    def evaluate(pulses):
        return costs(*(propagators(a, turns, pulses, target) for a in arms), ports)

    groups = [[], []]
    first = []
    for records in zip(*(evaluate(s) for s in series), strict=True):
        flat, only_zero, single = records[0]
        assert all(row[0] == flat for row in records)
        first.append(only_zero)
        entry = (single, sum(row[2] for row in records))
        groups[0].append(entry)
        if flat:
            groups[1].append(entry)
    assert [len(c) for c in groups] == [15625, 273]
    unit = SCALE**12
    print("Port 0 only, two rejection controls")
    assert bound(first, unit, width, expected[0]) > Fraction("0.0000038")
    for menu, label, ref in zip(
        groups, ("All", "Equal unpulsed transport"), expected[1:]
    ):
        print(label, "at 1/4, then six exposures")
        bound((a for a, b in menu), 3 * unit, width, ref[0])
        low = bound((b for a, b in menu), 18 * unit, width, ref[1])
        assert low > Fraction("0.02496")
        if label == "Equal unpulsed transport":
            assert low > Fraction("0.03435")


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the decoder test")
    faces = literal("screen.py", "FACES")
    numbering = literal("ports.py", "LEAN")
    matrices, rings = columns(faces, numbering)
    ports = tuple(numbering.index(i) for i in faces[0])
    opposite = tuple(numbering.index(11 - i) for i in numbering)
    arms = recorded_arms(ports)
    turns = rotations(faces, numbering, rings, opposite)
    step = {i: pulse(matrices, i) for i in ports}
    series = [step]
    base = Fraction(65, SCALE)
    error = base
    for _ in range(5):
        series.append(increment(series[-1], step))
        error = (1 + error) * (1 + base) - 1 + Fraction(13, 2 * SCALE)
    # Each row has two off-label amplitudes. Both arms together have six matrices.
    amplitude = (1 + error) ** 6 - 1
    width = 2 * amplitude * (2 + amplitude)
    assert width < Fraction(11, 10**8)
    print("Incident")
    compare(
        arms,
        turns,
        series,
        IDENTITY,
        ports,
        ("0.000004", ("0.000157", "0.024967"), ("0.010641", "0.034356")),
        width,
    )
    print("Antipodal")
    compare(
        arms,
        turns,
        series,
        opposite,
        ports,
        ("0.000044", ("0.001907", "0.037886"), ("0.007590", "0.057586")),
        width,
    )
    assert (1 - Fraction("0.00624")) ** 480 < Fraction("0.05")
    # sqrt(0.001) + sqrt(0.0159) < sqrt(0.02496).
    assert (Fraction("0.02496") - Fraction("0.0169")) ** 2 > 4 * Fraction(
        "0.001"
    ) * Fraction("0.0159")


if __name__ == "__main__":
    main()
