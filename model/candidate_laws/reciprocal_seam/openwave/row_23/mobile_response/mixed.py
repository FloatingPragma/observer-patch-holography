"""Terminal direct comparison on fresh copies before the odd-work measurement."""

from fractions import Fraction as F

COLOUR = F(10, 9)
TAG = F(-10, 3)


def prices(table):
    """Obtain signed full-turn prices from complete recorded basis work."""
    assert len(table) == 97
    for i, row in enumerate(table):
        n, *terms = row
        assert n == i - 48 and len(terms) == 12
        for j in (0, 1):
            # Entries are energy and odd colour work in eighteenth units.
            cost = F(terms[2 * (j + 2) + 1], 18)
            assert cost == F(10 * j - 3 * n, 9)
            for side in (-1, 1):
                moved = F(terms[2 * (j + side + 2) + 1], 18)
                assert moved - cost == side * COLOUR
                # For the same word the lower tag writes +3 instead of −1.
                assert -3 * (moved - cost) == side * TAG


def arms(a, b, direct, probability):
    """Apply a full + turn, a full − turn, or no turn. No partial flux."""
    assert direct in (COLOUR, TAG) and F(0) <= probability <= F(1)
    assert isinstance(probability, F)
    yes = (a + direct, b - direct)
    return tuple(
        (1 - probability) * off + probability * on for off, on in zip((a, b), yes)
    )


def contrast(a, b, direct, eps):
    assert eps > 0
    left, right = arms(a, b, direct, eps)
    return (left - right) / (2 * eps * direct)
