"""Connected exchange after one unbooked field step at five Level 202 births."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import exp, sqrt
from pathlib import Path

from model.candidate_laws.reciprocal_seam.electric import repair_terms, swap_term

RECEIPT = Path(__file__).resolve().parents[1] / "field_anchor/field_anchor.json"
DIGEST = "14fe4bf2950190431baabd4875fd73a1e0a22d185c3c276c96e0786e5e5a99e1"
KAPPA = 18


def sign_expectation(load, flip=False):
    """Only a *connected* exchange swaps the labels and the electric words."""
    terms = repair_terms(3*load, 6-3*load)
    vectors = {(t.collar, t.left, t.right, t.flux): F(str(t.amplitude)) *
               (-1 if flip and t.left == 5 else 1) for t in terms}
    if len(vectors) != 4 or sum(a*a for a in vectors.values()) != 1:
        raise ValueError("Unexpected strict instrument")
    result = F()
    for (c, u, v, f), a in vectors.items():
        if {u, v} != {4, 5}:
            raise ValueError("Missing charged pair")
        t = swap_term(u, v, f)
        result += a * vectors[c, t.left, t.right, t.flux]
    return result


def bounds_squared(m):
    """Bounds on the square of the spectral average, before exponentiation."""
    if not 0 <= m <= 9:
        raise ValueError("Mean outside the spherical bound")
    return F(4, 27)*m*m, m/(1-m/F(36))


def predictions():
    raw = RECEIPT.read_bytes()
    if sha256(raw).hexdigest() != DIGEST:
        raise ValueError("Formation receipt mismatch")
    for row in json.loads(raw)["apertures"]:
        m = sum(F(6, n) for n in row["corners"])
        lo, hi = bounds_squared(m)
        visibility = [exp(-sqrt(v)/(4*KAPPA)) for v in (hi, lo)]
        yield (row["endpoints"], m, sign_expectation(row["openingLoad"]),
               sign_expectation(row["openingLoad"], flip=True), visibility)


if __name__ == "__main__":
    for owners, mean, before, after, band in predictions():
        print(*owners, mean, before, after, *(f"{v:.9f}" for v in band))
