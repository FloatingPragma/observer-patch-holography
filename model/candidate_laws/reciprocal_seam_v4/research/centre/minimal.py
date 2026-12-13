"""Eliminate redundant centre coordinates at known electric calibration."""

from .rule import Q, Y


def centre(f, odd, sector=0):
    """Unique z, z mod 2 = odd and (z+f) mod 3 = sector."""
    if odd not in (0, 1):
        raise ValueError("Parity must be binary")
    return (3 * odd + 4 * (sector - f)) % 6


def next_parity(odd, old, new):
    return (odd + Y[new] - Y[old]) % 2


def verify():
    for old in range(len(Q)):
        assert (Y[old] + Q[old]) % 3 == 0
    for z in range(6):
        for f in range(-12, 13):
            k = (z + f) % 3
            assert centre(f, z % 2, k) == z
            for a in range(len(Q)):
                for b in range(len(Q)):
                    after = centre(f + Q[b] - Q[a], next_parity(z % 2, a, b), k)
                    assert after == (z + Y[b] - Y[a]) % 6
