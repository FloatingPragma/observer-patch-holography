"""Finite controls for the three comoving surveys. Run python3 -IBS common.py."""

from fractions import Fraction as F
from math import sin, sqrt

PHASE = F(1, 10)


def bound(k=F(1, 40), delta=F(1, 50000), h=F(1, 1000), eta=F(1, 100000)):
    m = 1 / (1 - k / 2)
    return (
        eta + 3 * (delta + k * k * m / 12 + k * k * m * m / 4 + k * (2 * h + h * h))
    ) / PHASE**2


def survey(frequency, local_scale, isotropic=False):
    # local_scale = d proper time / d local clock reading
    local_frequency = frequency * local_scale
    span = PHASE / local_frequency
    spectrum = (F(2, 3),) * 3 if isotropic else (2 * frequency**2, 0, 0)
    local = [x * local_scale**2 for x in spectrum]
    assert max(local) * span**2 <= F(1, 40)
    target = sum(local) / local_frequency**2
    measured = sum(sin(sqrt(k) * float(span)) ** 2 for k in local) / float(PHASE**2)
    assert abs(measured - target) < bound()
    return measured


def intersection(values, radius):
    return max(values) - radius, min(values) + radius


def main():
    rates = (F(1), F(2), F(3))
    error = 2 * bound()  # quiet and illuminated surveys
    assert error < F(172, 1000)
    for scales in ((F(1),) * 3, (F(2, 5), F(7, 3), F(4, 9))):
        a, b, c = [w * s for w, s in zip(rates, scales, strict=True)]
        assert c / a == (c / b) * (b / a)
        assert c / a != (c / b) * (b / a + F(1, 20))
        o, peer, held = [survey(w, s) for w, s in zip(rates, scales, strict=True)]
        rest = survey(rates[0], scales[0], True)
        rival = survey(rates[2], scales[2], True)
        lo, hi = intersection((o, peer), error)
        assert lo <= 2 <= hi and lo <= held <= hi
        assert abs(rest - o) < error
        assert rival + error < lo and abs(rival - F(2, 9)) < error
        print(
            "O, B, held C", o, peer, held, "isotropic C", rival, "radius", float(error)
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
