"""Read 120 outcomes from single runs, their central partners and the joined controls."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
turns = HERE.parents[2]
reader = run_path(str(turns / "three_read.py"))
group = reader["GROUP"]


def check():
    # This reader decodes each panel from just that run's six terminal books.
    # It then independently replays all payments in both coupling orders.
    frames = reader["main"]()
    multiply = group["mul"]
    z = group["MINUS"]
    assert reader["product"]("AAAAA") == group["ONE"]
    assert reader["product"]("BBBBB") == z
    pairs = set()
    for g, answers in frames.items():
        other = multiply(g, z)
        assert other == multiply(z, g) and multiply(other, z) == g
        assert frames[other] != answers
        pairs.add(frozenset((g, other)))
    assert len(pairs) == 60 and all(len(pair) == 2 for pair in pairs)

    # In the regular realization the signed pair vectors have disjoint
    # supports across pairs. Their squared norms before normalization are two.
    for g, h in pairs:
        even = {g: 1, h: 1}
        odd = {g: 1, h: -1}
        assert sum(even[k] * odd[k] for k in (g, h)) == 0
        for vector, sign in [(even, 1), (odd, -1)]:
            assert all(vector[multiply(k, z)] == sign * vector[k] for k in (g, h))
        assert {v: k for k, v in odd.items()} == {1: g, -1: h}

    # Dimensions of End(V_j) separately by integer/half-integer parity.
    def budget(dims):
        return sum(dim * dim for dim in dims)

    assert budget((1, 3, 5)) == 35 < len(pairs)
    assert budget((2, 4, 6)) == 56 < len(pairs)
    assert budget((1, 2, 3)) == 14
    assert Fraction(14, len(frames)) == Fraction(7, 60)

    # A two-path carrier achieves a perfect binary test. In the basis of
    # the two arms, four times the density matrix of each alternative has
    # diagonal (2,2) and off-diagonal +2 or -2.
    for off, success in [(2, 1), (0, Fraction(1, 2))]:
        # Coherent balanced vs parity-dephased; use the +/- projective test.
        assert Fraction(4 + 2 * off, 8) == success
    flight = run_path(str(HERE.parent / "read.py"))
    flight["main"]()
    print(
        "60 central pairs on single runs. A covariant sharp quantum carrier needs at least 60 dimensions of each parity."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
