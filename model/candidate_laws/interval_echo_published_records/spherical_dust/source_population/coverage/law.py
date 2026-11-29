"""Exact joint publication law for an independently stopped native quarter clock."""

from fractions import Fraction as Q


CAP = 9
OMISSION = tuple(Q(i, 4) for i in range(5))
REFERENCE = (12, 10, 3, 8)


def stop_probability(n):
    if not 1 <= n <= CAP:
        raise ValueError("terminal appointment outside the enrolled range")
    return Q(1, 2 ** min(n, CAP - 1))


def phase_word(q, n, opposite=True):
    if not 0 <= q <= 1 or not 1 <= n <= CAP:
        raise ValueError("unphysical observation probability or dwell")
    # z_0=1 and z_1=0 for an occupied starting rail. Each missed
    # intermediate read preserves the transverse component of the quarter turn.
    z = (-q) ** (n // 2) if n % 2 == 0 else Q(0)
    coincidence = (1 - z if opposite else 1 + z) / 4
    return (coincidence, Q(1, 2) - coincidence, Q(1, 2) - coincidence, coincidence)


def connected(q):
    return (64 * q - 16 * q**2 + 4 * q**3 - q**4) / 1024


def law(q):
    words = tuple(
        sum(stop_probability(n) * phase_word(q, n)[i] for n in range(1, CAP + 1))
        for i in range(4)
    )
    assert sum(words) == 1 and words[3] == Q(1, 4) + connected(q)
    assert words[1] + words[3] == words[2] + words[3] == Q(1, 2)
    return words


def source_multiplier(q):
    c = law(q)[3]
    return 1 + 2 * c
