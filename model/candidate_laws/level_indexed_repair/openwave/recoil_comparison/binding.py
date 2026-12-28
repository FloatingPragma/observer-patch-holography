"""Exact positive and degeneracy controls for a reciprocal photon energy comparison."""
from fractions import Fraction as F


def edges(separated, bound):
    if not separated > bound > 0:
        raise ValueError("A positive bound rest energy below the continuum is required.")
    delta = separated**2 - bound**2
    return delta / (2*separated), delta / (2*bound)


def binding(k, t):
    return 2*k*t / (k+t)


def recover(k, t):
    if not t > k > 0:
        raise ValueError("The exclusive rest-channel inversion requires T > K > 0.")
    b = binding(k, t)
    return b, b*t/(t-k), b*k/(t-k)


def held_threshold_squared(separated, k):
    return (separated*k)**2 / (separated**2 - 2*separated*k)


def intervals(k, t, half_width):
    """Independent rectangular absolute bounds. Correlated data can narrow them."""
    kl, kh, tl, th = k-half_width, k+half_width, t-half_width, t+half_width
    assert min(kl, tl) > 0 and th > kl
    b = (binding(kl, tl), binding(kh, th))
    if tl <= kh:
        return b, None, None
    _, sl, dl = recover(kl, th)
    _, sh, dh = recover(kh, tl)
    return b, (sl, sh), (dl, dh)


def decimal(v):
    return f"{float(v):.9f}"


def check():
    fixtures = [(F(11), F(9)), (F(1878), F(1878)-F("2.224"))]
    for s, d in fixtures:
        k, t = edges(s, d)
        assert (s-k)**2 == d**2+k**2 and (d+t)**2 - t**2 == s**2
        assert recover(k, t) == (s-d, s, d)
        assert k < s-d < min(t, 2*k)
        assert held_threshold_squared(s, k) == t*t
        print(f"S={s} d={d}: K={k} T={t} B={s-d}")
    s, d = fixtures[-1]
    k, t = edges(s, d)
    print("Synthetic MeV: K, T and separation", *(decimal(v) for v in (k, t, t-k)))
    for width in map(F, ("0.000001", "0.001", "0.002")):
        b, free, bound = intervals(k, t, width)
        print("Half-width", decimal(width), "B", list(map(decimal, b)),
              "S", list(map(decimal, free)) if free else "unbounded above",
              "d", list(map(decimal, bound)) if bound else "unbounded above")
        assert b[0] < s-d < b[1]
        if free:
            assert free[0] < s < free[1] and bound[0] < d < bound[1]
    # The same absolute unit and capture line admit many distinct nuclear rest scales.
    for other_t in (F(3), F(5, 2)):
        _, s2, d2 = recover(F(2), other_t)
        assert edges(s2, d2) == (2, other_t)
    # A common boost of the zero-relative-speed initial pair can spoil a lab-frame inversion.
    gamma, gamma_v = F(5, 4), F(3, 4)
    assert gamma**2 - gamma_v**2 == 1
    lab_forward = k/(gamma-gamma_v)
    assert lab_forward == 2*k and lab_forward > t
    # Positive incoming relative energy changes the invariant even in the pair rest frame.
    warm_k, _ = edges(s+F("0.0001"), d)
    warm_b, _, _ = recover(warm_k, t)
    assert k < warm_k < t and warm_b > s-d
    # A tagged breakup above threshold fits the equations with the WRONG inferred masses.
    detection = t+F("0.010")
    inferred = recover(k, detection)
    assert d*d+2*d*detection > s*s and inferred[0] > s-d
    # Two opposite capture photons can leave d at rest, with a different energy per photon.
    line = (s-d)/2
    assert 2*line+d == s and line != k and 2*line != k
    print("All synthetic checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
