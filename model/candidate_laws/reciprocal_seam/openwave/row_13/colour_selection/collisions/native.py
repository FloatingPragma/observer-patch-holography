"""What a completed service and a classically booked swap do to colour."""

from fractions import Fraction
from itertools import product

from .....electric import CHARGE_THIRDS, LinkTerm, repair_terms, swap_term

COLOUR = (1, 2, 3)


def run():
    q = CHARGE_THIRDS
    assert q == (0, 1, 1, 1, 0, -3, -3)
    flux = Fraction(5, 7)
    quiet = strict = touches = 0
    for i, j in product(range(7), repeat=2):
        col = repair_terms(i, j, flux)
        if {i, j} == {0, 6}:
            strict += 1
            assert len(col) == 4
            expected = {
                (a, b, flux + q[a] - q[i], (coin, (i - j) // 3), sign)
                for a, b, sign in ((4, 5, 1), (5, 4, -1))
                for coin in (0, 1)
            }
            assert all(t.prior_flux == flux for t in col)
            assert {
                (t.left, t.right, t.flux, t.collar, int(2 * t.amplitude)) for t in col
            } == expected
            assert all((2 * t.amplitude) ** 2 == 1 for t in col)
        else:
            quiet += 1
            assert col == (LinkTerm(i, j, flux, 1, None, flux),)
        assert swap_term(i, j, flux) == LinkTerm(
            j, i, flux + q[j] - q[i], 1, None, flux
        )
        touches += int(i in COLOUR or j in COLOUR)
    assert (quiet, strict, touches) == (47, 2, 33)
    return {
        "columns": quiet + strict,
        "quiet": quiet,
        "strict": strict,
        "touch_colour": touches,
        "swap_columns": quiet + strict,
        "colour_given_six_singles": str(Fraction(3, 5) ** 6),
    }


if __name__ == "__main__":
    print(run())
