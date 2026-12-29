"""Reduced-mass comparison on Ada and Bea's original signed optical books."""

from fractions import Fraction as F
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path


LAB = Path(__file__).resolve().parents[5] / "openwave/chamber/line_weights"
BOOK = run_path(str(LAB / "read.py"))
DIPOLE = run_path(str(LAB / "hydrogen.py"))
CERT = run_path(str(LAB / "certificate.py"))


def gap(n):
    return F(1, 4) - F(1, n * n)


def shift(x, q):
    return q * (1 + x) / (q + x)


def inverse(r, q):
    assert 1 < r < q
    return q * (r - 1) / (q - r)


def chamber():
    red, rows = BOOK["scores"]()
    assert red == F(853, 16384)
    source = {n: (c, w) for n, arm, c, w, _, _ in rows if arm == "fillable"}
    blank = {n: w for n, arm, _, w, _, _ in rows if arm == "alreadyFull"}
    # Change reduced mass by a factor of 7, holding the Coulomb coupling fixed.
    for n in (3, 4, 5, 6):
        centre, (low, high) = source[n]
        for mu in (F(1), F(7)):
            red_clock = red / (mu * gap(3))
            assert red_clock * (mu * gap(n)) == centre
            a = 1 / mu
            raw = a**2 * (
                DIPOLE["radial_strength"](n, 0) / 3
                + F(4, 15) * DIPOLE["radial_strength"](n, 2)
            )
            assert raw / (18 * a**2) == DIPOLE["weight"](n)
            assert blank[n][1] < low <= raw / (18 * a**2) <= high
    return {n: source[n][0] for n in (3, 4, 5, 6)}


def page_trial(r):
    """Compare one published measure and one specified dilation on the fixed clock."""
    trace = BOOK["books"]()["fillable"]
    atoms = json.loads(decompress((LAB / "measures.json.gz").read_bytes()))["fillable"]
    grid, weight, amp = (CERT[k] for k in ("GRID", "WEIGHT", "AMPLITUDE"))
    table = CERT["cosine_table"]()
    t = len(trace) // 2  # first contact index beyond the original weight prefix
    assert t == 65536 and len(atoms) == 532 and sum(w for _, w in atoms) == weight
    # Nearest phase point has angular error <= pi/grid. The original verifier
    # bounds the fixed-point table's absolute amplitude error by 2/amp.
    error = CERT["GAIN"] * (F(22, 7 * grid) + F(2, amp))
    assert error < F(99, 1000)

    def code(factor):
        total = 0
        for f, w in atoms:
            phase = F(t * f * grid, CERT["FREQUENCY"]) * factor
            total += w * int(table[round(phase) % grid])
        return F(total * CERT["GAIN"], amp * weight)

    actual = int(trace[t])
    original, shifted = code(F(1)), code(r)
    assert abs(actual - original) + error < 1
    assert abs(actual - shifted) - error > 1
    print(
        f"Contact {t}: received {actual}, supplied witness {float(original):.3f}, "
        f"dilated witness {float(shifted):.3f}, numerical error <0.099 code."
    )


def main():
    assert __debug__
    centres = chamber()
    proton = F("1836.152673426")  # 2022 CODATA central values in electron units
    deuteron = F("3670.482967655")
    x, q = 1 / proton, deuteron / proton
    r = shift(x, q)
    assert inverse(r, q) == x
    width = F(24, 65536)
    displacements = [(r - 1) * v / width for v in centres.values()]
    assert all(0 < d < F(1, 16) for d in displacements)
    print(
        f"H/D-like frequency shift {float(r - 1):.9f}; fractions of half-width",
        [round(float(d), 6) for d in displacements],
    )

    # Independent synthetic fixed-clock spectrum on two reference masses. Use
    # red only for the inference and retain all higher lines as predictions.
    m = F(1)
    frequencies = [
        {n: 11 * (m * ref / (m + ref)) * gap(n) for n in centres}
        for ref in (F(3), F(6))
    ]
    first, second = frequencies
    measured = second[3] / first[3]
    assert inverse(measured, F(2)) == F(1, 3)
    # The inverse grows with the frequency ratio and falls with the reference
    # mass ratio. Allow a shared rectangular error enclosure on both.
    margin = F(1, 1000)
    assert inverse(measured - margin, 2 + margin) < F(1, 3)
    assert F(1, 3) < inverse(measured + margin, 2 - margin)
    assert all(second[n] == measured * first[n] for n in (4, 5, 6))
    shifted_line = second[5] + F(1, 100)
    assert shifted_line * first[3] != first[5] * second[3]
    print(
        "Two-reference control gives R=8/7, m/M1=1/3; three held lines pass, "
        "a changed level-5 frequency fails."
    )
    page_trial(r)


if __name__ == "__main__":
    main()
