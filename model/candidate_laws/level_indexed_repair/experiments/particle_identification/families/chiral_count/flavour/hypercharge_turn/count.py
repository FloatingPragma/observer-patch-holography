"""Enumerate all hypercharge assignments after saturation of the signed character."""

from fractions import Fraction
from itertools import combinations_with_replacement
from math import gcd
from pathlib import Path
from runpy import run_path

LIB = run_path(str(Path(__file__).resolve().parents[1] / "count.py"))
Field, Colour = LIB["Field"], LIB["Colour"]
ONE, THREE, ANTI = LIB["ONE"], LIB["THREE"], LIB["ANTI"]


def blocks(colour, weak, size, budget):
    # q = 6Y. Every individual q² is smaller than the full budget 36·12.
    options = []
    for q in range(-20, 21):
        field = Field(colour, weak, q)
        if (
            field.allowed()
            and field.traces()[2] <= budget
            and (q or colour != ONE or weak != 1)
        ):
            options.append(q)
    degree = colour.dimension * weak
    for charges in combinations_with_replacement(options, size):
        cost = degree * sum(q * q for q in charges)
        if cost <= budget:
            yield charges, cost


def scan():
    # Use 36 Tr(Y²) <= 431. Neutral singlets do not affect any reading.
    for qs, qc in blocks(THREE, 2, 3, 431):
        for anti, ac in blocks(ANTI, 1, 6, 431 - qc):
            if 2 * sum(qs) + sum(anti):
                continue
            for size in range(4):
                for ls, lc in blocks(ONE, 2, size, 431 - qc - ac):
                    if 3 * sum(qs) + sum(ls):
                        continue
                    budget = 431 - qc - ac - lc
                    for n in range(budget // 36 + 1):
                        for es, ec in blocks(ONE, 1, n, budget):
                            charges = qs * 6 + anti * 3 + ls * 2 + es
                            if sum(charges) or sum(q**3 for q in charges):
                                continue
                            yield qs, anti, ls, es, Fraction(431 - budget + ec, 36)


def colour_blocks():
    # Every colour irrep fits individually; the index grows in each Dynkin label.
    assert Colour(3, 0).twice_index == Colour(0, 3).twice_index == 15
    options = []
    for p in range(3):
        for q in range(3):
            colour = Colour(p, q)
            if colour == ONE:
                continue
            for w in range(1, 4):
                # w >= 4 costs at least 15 in I_w for nontrivial colour.
                residue = (-2 * (p - q) - 3 * (w - 1)) % 6
                f = Field(colour, w, residue)
                iw, ic, _, anomaly, *_ = f.traces()
                if iw < 13 and ic < 13:
                    options.append((p, q, w, residue, iw, int(ic), int(anomaly)))

    def extend(start, chosen, iw, ic, anomaly):
        if not anomaly:
            yield chosen
        for i in range(start, len(options)):
            entry = options[i]
            wi, ci, cubic = entry[-3:]
            if iw + wi < 13 and ic + ci < 13:
                yield from extend(
                    i, chosen + (entry,), iw + wi, ic + ci, anomaly + cubic
                )

    yield from extend(0, (), 0, 0, 0)


def phase_tests():
    passing = [set(), set()]
    spectra = 0
    for block in colour_blocks():
        spectra += 1
        bins = [0] * 6
        phase = 0
        for p, q, w, residue, iw, ic, cubic in block:
            bins[residue] += ic
            phase += (0, 1, 1, 0, -1, -1)[residue] * w * Colour(p, q).dimension
        # After spending all but <1/2 of the weak index, no other
        # weak nonsinglet fits. Integral lifts q -> q+6 cannot change
        # the weak-hypercharge anomaly modulo 6·gcd(2Iw for each field).
        if sum(e[-3] for e in block) == 12 and sum(e[-3] * e[3] for e in block) % (
            6 * gcd(*(e[-3] for e in block))
        ):
            continue
        key = tuple(sorted((p, q, w) for p, q, w, *_ in block))
        for result, keep in zip(
            passing, (phase > 27, bins[1] > 4 and bins[2] > 0), strict=True
        ):
            if keep:
                result.add(key)
    expected = tuple(sorted([(1, 0, 2)] * 3 + [(0, 1, 1)] * 6))
    assert passing == [{expected}, {expected}]
    print(
        f"{spectra} colour-anomaly-free blocks within both index budgets; each phase test selects the same block."
    )


def check_control(fields, expected):
    totals = LIB["sum_traces"](fields)
    iw, ic, s, *anomalies = totals
    assert all(f.allowed() for f in fields) and not any(anomalies) and iw % 2 == 0
    weights = [sum(f.traces()[1] for f in fields if f.q % 6 == r) / 2 for r in (1, 2)]
    phase = sum(
        (0, 1, 1, 0, -1, -1)[f.q % 6] * f.weak * f.colour.dimension for f in fields
    )
    assert (iw / 2, ic / 2, Fraction(s, 36), phase, *weights) == expected


def main():
    phase_tests()
    result = list(scan())
    assert result == [((1, 1, 1), (-4, -4, -4, 2, 2, 2), (-3, -3, -3), (6, 6, 6), 10)]
    print("All allowed hypercharge lifts leave one charged roster (6Y):", result[0])
    family = (
        LIB["Q"],
        LIB["L"],
        Field(ANTI, 1, -4),
        Field(ANTI, 1, 2),
        Field(ONE, 1, 6),
    )
    check_control(family * 3, (6, 6, 10, 36, 3, 3))
    check_control(family * 2, (4, 4, Fraction(20, 3), 24, 2, 2))
    sextet = (
        (Field(Colour(2, 0), 1, 2),)
        + (Field(ANTI, 1, -4),) * 4
        + (Field(ANTI, 1, 2),) * 3
    )
    sextet += (Field(ONE, 1, 6),) * 3 + (Field(ONE, 3, 0),) * 3
    check_control(sextet, (6, 6, 10, 27, 0, 6))
    anti_sextet = (LIB["Q"], LIB["L"]) * 3 + (
        Field(LIB["SIXBAR"], 1, -2),
        Field(THREE, 1, 4),
    )
    anti_sextet += (Field(ONE, 1, -6), Field(ONE, 1, 6)) * 3
    check_control(anti_sextet, (6, 6, 10, 9, 3, 0))
    print(
        "Ordinary, two-family and both chiral sextet controls pass the full anomaly checks."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
