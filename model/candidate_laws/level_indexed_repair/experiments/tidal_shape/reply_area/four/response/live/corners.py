"""Exact local test for the quiet echo. No graph distances are measured here."""

from itertools import product


def passes(left, right, turns):
    # Bits 1 and 2 allow the other two neighbours of S to pay C or X.
    # A missing neighbour or drain gives no additional choice.
    def choices(mask):
        return [0] + [k for k in (1, 2) if mask & k]

    for y, z, offset, following, advance in product(
        choices(left), choices(right), range(3), (False, True), turns
    ):
        # Count issues from C and X that reach B in time. Offset is
        # the position of B in X's service, with the first door at 0.
        c = 1 + (y == 1) + (z == 1)
        x = (y == 2) + (z == 2)
        returns = ((-advance) % 3 < c) + (offset < x)
        actual = 2+returns if following or returns else None
        wanted = 3 if not advance else (2 if following else None)
        if actual != wanted:
            return False
    return True


def check():
    for a, b in product(range(4), repeat=2):
        one = not ((a | b) & 2) and not (a & b & 1)
        assert passes(a, b, (0, 1)) == one
        assert passes(a, b, (0, 1, 2)) == (a == b == 0)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    print("All 16 contact patterns checked for both preparation classes.")
