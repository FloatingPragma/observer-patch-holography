"""Weigh the carrier at an observed meeting of two transfers."""

import math
import numpy as np
from ..unison_tally.meters import require
from ..unison_opposed.wave import E, Z

down = lambda x: math.nextafter(x, -math.inf)
up = lambda x: math.nextafter(x, math.inf)


class Band:
    def __init__(self, l, h=None):
        self.l = float(l)
        self.h = float(l if h is None else h)
        if self.l > self.h:
            raise ArithmeticError("empty")

    def __neg__(self):
        return Band(-self.h, -self.l)

    def __add__(self, v):
        v = box(v)
        return Band(down(self.l + v.l), up(self.h + v.h))

    __radd__ = __add__

    def __sub__(self, v):
        return self + (-box(v))

    def __rsub__(self, v):
        return (-self) + v

    def __mul__(self, v):
        v = box(v)
        a = [x * y for x in (self.l, self.h) for y in (v.l, v.h)]
        return Band(down(min(a)), up(max(a)))

    __rmul__ = __mul__

    def __truediv__(self, v):
        v = box(v)
        if v.l <= 0 <= v.h:
            raise ZeroDivisionError
        return self * Band(down(1 / v.h), up(1 / v.l))

    def __rtruediv__(self, v):
        return box(v) / self

    def root(self):
        require(self.h >= 0, "nonnegative")
        return Band(max(0, down(math.sqrt(max(0, self.l)))), up(math.sqrt(self.h)))

    def values(self):
        return [self.l, self.h]

    def mid(self):
        return (self.l + self.h) * 0.5

    def width(self):
        return self.h - self.l

    def admits(self, v):
        return self.l <= v <= self.h

    def common(self, v):
        return Band(max(self.l, v.l), min(self.h, v.h))


def box(x):
    return x if isinstance(x, Band) else Band(x)


def obs(x, e=E):
    return Band(down(x - e), up(x + e))


def weigh(a, b):
    vi, ii, ti = a
    vo, io, to = b
    # The same two unknowns in these directions. The carrier points
    # through the contact, so both signed displacements are positive.
    di = (1 - vi * vi) * ii / 2
    do = (1 - vo * vo) * io / 2
    u = (di + do) / (vo - vi)
    p = u * vi + di
    return u, p, ((u - p) * (u + p)).root()


def crossings(t, x, g, h, breaks, i, j, marks, unit, q, y):
    # Comparisons after calibration, in the coordinates of the shared home.
    for s in range(2, len(x)):
        c = np.flatnonzero(breaks[s] > 0.5)
        if len(c) != 2 or not (breaks[s, c] == 1).all():
            continue
        middle = {i[c[0]], j[c[0]]} & {i[c[1]], j[c[1]]}
        require(len(middle) == 1, "local overlap")
        who = middle.pop()
        require(marks[s, who] - marks[s - 1, who] == unit[who], "unit")
        if min(t[s, c]) < 1.0e-4 or min(abs(x[s, c])) < 1.0e-4:
            continue
        sides = {}
        for d in c:
            sign = 1 if x[s, d] > 0 else -1
            sense = sign if j[d] == who else -sign
            delta = obs(sign * x[s, d])
            duration = obs(t[s, d])
            v = delta / duration
            impulse = q * sign * (obs(g[s, d]) + obs(h[s, d])) * duration / 2
            # Third detector. Neither this reading nor any arm power
            # enters the inversion below.
            opposite = j[d] if i[d] == who else i[d]
            location = y[s - 1 if sense == 1 else s, opposite]
            require(delta.l - E <= location <= delta.h + E, "spatial receipt")
            sides[sense] = (v, impulse, duration)
        require(len(sides) == 2, "through")
        yield int(s), int(who), sides[1], sides[-1]


def mechanical(t, x, g, h, breaks, i, j, marks, unit, q, y, e, phase, W, margin):
    if not q:
        return {}
    found = bounded = good = 0
    joint = None
    start = None
    data = []
    for s, who, one, two in crossings(t, x, g, h, breaks, i, j, marks, unit, q, y):
        found += 1
        try:
            u, p, mu = weigh(one, two)
        except ZeroDivisionError:
            continue
        bounded += 1
        vi, ii, ti = one
        vo, io, to = two
        before = u - vi * ii
        after = u + vo * io
        angle = u * (ti + to) - p * (vi * ti + vo * to)
        shift = phase[s] * phase[s - 1].conjugate()
        require(
            before.l - 4 * E <= e[s - 1] <= before.h + 4 * E
            and after.l - 4 * E <= e[s] <= after.h + 4 * E,
            "independent debit",
        )
        mismatch = abs(np.exp(-1.0j * angle.mid()) - shift)
        require(mismatch <= angle.width() / 2 + 5 * Z, "clock")
        joint = mu if joint is None else joint.common(mu)
        w0 = before - obs(W[:s].sum(), margin[:s].sum() + 1.0e-10)
        start = w0 if start is None else start.common(w0)
        if mu.width() < 0.02 and mu.l > 0:
            good += 1
            data.append(
                dict(
                    row=s,
                    home=who,
                    mass=mu.values(),
                    energy=u.values(),
                    turn=angle.values(),
                    opening=w0.values(),
                    v=[vi.mid(), vo.mid()],
                    mismatch=float(mismatch),
                )
            )
    return dict(
        found=found,
        bounded=bounded,
        good=good,
        weight=joint.values() if joint else None,
        initial=start.values() if start else None,
        example=data[:1],
    )
