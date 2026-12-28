"""Exact recovery of both mass ratios from unordered, coplanar forward bearings."""

from fractions import Fraction as Q
from itertools import product


def transverse_squared(h, f, t):
    return t * (h - f * t)


def recover(events, *, calibrated=True):
    """Enumerate which outgoing longitudinal share belongs to the target."""
    pairs = [(min(t, 1 - t), y2) for t, y2 in events]
    assert all(0 < t <= Q(1, 2) and y2 > 0 for t, y2 in pairs)
    assert len({t for t, _ in pairs}) == len(pairs) >= 2
    fits = set()
    for flip in product((False, True), repeat=len(pairs)):
        pts = [
            (1 - t if swap else t, y2)
            for (t, y2), swap in zip(pairs, flip, strict=True)
        ]
        (x, v), (y, w) = pts[:2]
        f = (v / x - w / y) / (y - x)
        h = v / x + f * x
        if calibrated and not (0 < h < 2 and 0 < f < 1 and (2 - h) ** 2 >= 4 * (1 - f)):
            continue
        if all(transverse_squared(h, f, t) == z for t, z in pts):
            fits.add((h, f))
    return fits


def mass_ratios(h, f):
    """Incident energy/target mass and squared projectile/target mass (c=1)."""
    return (2 - h) / h, ((2 - h) ** 2 - 4 * (1 - f)) / h**2


def main():
    light = Q(1, 2), Q(7, 16)
    heavy = Q(2, 3), Q(3, 4)
    shares = [Q(2, 5), Q(2, 3), Q(8, 15), Q(1, 4)]
    events = [(t, transverse_squared(*light, t)) for t in shares]
    first = recover(events[:3])
    assert {light, heavy} <= first
    assert recover(events) == {light}
    assert mass_ratios(*light) == (3, 0)
    assert mass_ratios(*heavy) == (2, Q(7, 4))
    assert all(
        transverse_squared(*heavy, 1 - t if i < 2 else t) == y2
        for i, (t, y2) in enumerate(events[:3])
    )
    t, held = events[3]
    rival = [transverse_squared(*heavy, x) for x in (t, 1 - t)]
    assert held not in rival
    # Indexed by unordered directions: permuting the prongs at any event
    # gives every detector outcome in a different order, with the same fit.
    assert recover([(1 - t, y) for t, y in reversed(events)]) == {light}
    massive = [(t, transverse_squared(*heavy, t)) for t in shares]
    assert recover(massive) == {heavy}
    print(
        "Three angular pairs allow a massless projectile and a heavier-than-target projectile."
    )
    print("Held transverse square:", held, "versus", *rival)
    print("Four unordered pairs recover the correct mass ratios on each standard.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
