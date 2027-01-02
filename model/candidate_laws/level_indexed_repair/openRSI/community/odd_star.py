"""Exact binary-report quantum star tests. Run python3 -IBS odd_star.py."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product


def subs(mask):
    full = mask
    while mask:
        yield mask
        mask = (mask - 1) & full
    yield 0


def parity(mask):
    return (-1) ** mask.bit_count()


def check(m, t):
    allbits = (1 << m) - 1
    masks = range(1 << m)
    corrections = {
        k: (k.bit_count() % 2) - (k & 1)
        for k in masks
        if k.bit_count() > 1 and k.bit_count() % 2 != k & 1
    }
    L = 2**m
    u = t * t
    a = u * u
    A = a ** (m + 1)
    B = a**m
    C = B * (m * u + F(len(corrections), L * L))
    W = 1 + u**3
    D = (1 + a) ** (m + 1)
    omega = 1 / (1 + 2 * L * t) ** 2
    p = a / (1 + a)
    Q = (1 + u) / W
    H = (A + u**3 * C) / W
    d = u**3 * (A + B + C) / (2 * W)
    J = (A + B) / 2
    E = sum(u * L**2 * B for k in corrections if k & 1)
    z = 1 - m * d / A
    h = (H - m * d) / A
    ell = 2 * (J - d - E) / (B * (1 + a))
    assert z > 0 and h > 0 and ell > 0
    # Rational enclosure of v=2^(1/m) and a rational approximation to the priors.
    lo, hi = F(1), F(2)
    for _ in range(50):
        x = (lo + hi) / 2
        if x**m < 2:
            lo = x
        else:
            hi = x
    upper = Q / (omega * min(z, h, ell) * (1 + lo) ** m)
    r = lo / (1 + lo)
    R = r ** (m - 1)
    S = (1 - r) ** (m - 1)
    rr = [S / (R + S)] + [r] * (m - 1)
    s = S / (R + 2 * S)
    # Inputs indexed by the zero positions k on the first m sites and Charlie bit y.
    rays = [{(0, 1): F(1)}]
    rays.append(
        {**{(k, 1): u ** (k.bit_count() - 1) for k in masks if k & 1}, (0, 0): t}
    )
    for i in range(1, m):
        rays.append({(1 << i, 1): F(1), (0, 0): t})
    for k, b in corrections.items():
        rays.append({(k, 1): b * L * t * u ** (k.bit_count() - 1), (0, 0): F(1, L)})
    assert len(corrections) <= L**2
    diff = (
        m * u
        + (1 + u * u) ** (m - 1)
        - 1
        + sum(L**2 * u ** (2 * k.bit_count() - 1) for k in corrections)
    )
    assert diff <= (2 * L * t) ** 2
    # Unnormalized list weights. k is the missing set, b the missing primed bits.
    mu = defaultdict(F)
    for k, b in product(masks, repeat=2):
        size = k.bit_count()
        y1 = a ** (m - size + 1) / L
        y0 = a ** (m - size) / L
        v = int(size >= 2 and k in corrections) * L**2 * u * B
        if not k:
            star = A * int(b == allbits)
            circle = (1 - omega) * A / L
        else:
            if k & 1:
                star = B * int(b <= 1) / 2 + v / L
                circle = y1 - omega * (B + v) / L
            else:
                star = (B * int(size == 1) + v) / L
                circle = y1 - omega * star
            if k == 1:
                star += A * parity(b & 1) * int(b <= 1) / 2
            elif size == 1:
                for j in masks:
                    rest = j & ~1
                    if rest and (rest & -rest) == k:
                        star -= A * (parity(j) + (j & 1)) * parity(j & b) / L
            if k & 1:
                for j in subs(k & ~1):
                    if j:
                        circle -= omega * B * 2 ** j.bit_count() * parity(j & b) / L
        star0 = C / L if not k else F(0)
        circle0 = y0 - omega * star0
        for report, y, total, both in (
            (0, 1, omega * star, omega * star / W if k else F(0)),
            (
                0,
                0,
                omega * star0,
                omega * (A * int(b == 0) + u**3 * C / L) / W if not k else F(0),
            ),
            (1, 1, circle, circle / W),
            (
                1,
                0,
                circle0,
                (u**3 * circle0 - 2 * omega * A * (size % 2) * parity(k & b) / L) / W,
            ),
        ):
            assert 0 <= both <= total, (k, b, report, y)
            mu[k, b, y, 1, report] = both
            mu[k, b, y, 0, report] = total - both
    assert sum(mu.values()) == D
    # Product capacities, exact success via finite domination.
    prior = {}
    eta = F(1)
    for k, b, y, yp in product(masks, masks, (0, 1), (0, 1)):
        chance = F(1)
        for i, r0 in enumerate(rr):
            rare = p * (1 - r0 if (b >> i) & 1 else r0)
            chance *= F(1, 2) - rare if (k >> i) & 1 else rare
        chance *= ((1 - p * (1 + Q - s), p * (Q - s)), (p * (1 - s), p * s))[y][yp]
        prior[k, b, y, yp] = chance * D
        need = mu[k, b, y, yp, 0] + mu[k, b, y, yp, 1]
        if need:
            eta = min(eta, chance * D / need)
    assert eta <= upper
    assert sum(prior.values()) == D
    observed = defaultdict(F)
    for (k, b, y, yp), cap in prior.items():
        star = eta * mu[k, b, y, yp, 0]
        circle = eta * mu[k, b, y, yp, 1]
        failure = cap - star - circle
        assert min(star, circle, failure) >= 0
        for X, prime in product(masks, (0, 1)):
            data = (X, prime, (k & ~X) | (b & X), yp if prime else y)
            for index, v0 in enumerate((star, circle, failure)):
                observed[data, index] += v0
    measured = {}
    # Direct contraction of the supplied relay rays with all local settings.
    for X, prime, b, y in product(masks, (0, 1), masks, (0, 1)):
        scale = 2 ** X.bit_count() * (W if prime else 1)

        def amp(k, z):
            if (k ^ b) & ~X:
                return 0
            f = u ** (m - k.bit_count() + z) * parity(X & b & ~k)
            if prime:
                return f * ((t**3, 1) if y else (1, -(t**3)))[z]
            return f if y == z else 0

        star = (
            omega
            * sum(sum(w * amp(k, z) for (k, z), w in ray.items()) ** 2 for ray in rays)
            / scale
        )
        measured[X, prime, b, y] = star / omega
        total = (
            D
            * (F(1, 2) ** X.bit_count())
            * p ** (allbits & ~X & ~b).bit_count()
            * (1 - p) ** (b & ~X).bit_count()
        )
        rate = p * Q if prime else p
        total *= rate if y else 1 - rate
        for index, v0 in enumerate(
            (eta * star, eta * (total - star), (1 - eta) * total)
        ):
            assert observed[(X, prime, b, y), index] == v0, (X, prime, b, y, index)
    assert measured[0, 0, 0, 1] == A and measured[0, 1, 0, 1] == H
    for i in range(m):
        j = 1 << i
        assert measured[0, 0, j, 0] == 0
        assert measured[j, 0, 0, 1] == J
        assert H + J - measured[j, 1, 0, 1] == d
    assert sum(measured[allbits - 1, 0, b, 1] for b in masks if b & 1 and b != 1) <= E
    # Strict decimal bounds, rounded outwards.
    precision = 10**10
    a0, a1 = int(eta * precision), int(upper * precision) + 1
    b0, b1 = int(precision / (1 + hi) ** m), int(precision / (1 + lo) ** m) + 1
    assert a0 < eta * precision <= upper * precision < a1
    assert b0 < precision / (1 + hi) ** m < precision / (1 + lo) ** m < b1

    # Compare the finite upper to u_n^n from COMMON_COMMAND without floating point.
    def lower_root(n):
        left, right = F(1, 2), F(2, 3)
        for _ in range(40):
            mid = (left + right) / 2
            if mid**n < (1 - mid) ** (n - 1):
                left = mid
            else:
                right = mid
        return left

    assert F(a1, precision) < lower_root(m + 1) ** (m + 1)
    print(
        f"n={m + 1} t={t} critical in (0.{a0:010}, 0.{a1:010}), "
        f"limit in (0.{b0:010}, 0.{b1:010}), cells={len(observed)}"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for x, xp, y, yp in product((0, 1), repeat=4):
        score = x * yp + xp * y - xp * yp + (1 - x) * (1 - y)
        assert score in (0, 1)
        if not score:
            if x * y:
                assert xp == yp == 0
            if x * yp:
                assert xp == 1 and y == 0
            if xp * y:
                assert x == 0 and yp == 1
    for m in (2, 3, 4):
        check(m, F(1, 10**7))
