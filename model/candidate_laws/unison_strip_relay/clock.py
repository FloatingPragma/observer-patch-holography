"""Compare echo displays at the two banks. No timestamp from another home."""

from fractions import Fraction
from math import isqrt
from .stages import DISPLAY
from .machine import (
    WORK,
    REFUND,
    BANK_IN,
    BANK_OUT,
    OUT_A,
    OUT_B,
    SENT,
    ECHO,
    PING,
    REPLY,
    SECOND,
    AGAIN,
    LATER,
    LAST,
    ACCEPT,
    ARRIVE,
    REJECT,
    RISING,
    FLASH,
    TO_SOURCE,
    SOURCE_BACK,
    MIRROR_BACK,
    SOURCE_OTHER,
    MIRROR_OTHER,
    LEFT,
    RIGHT,
    need,
    longest,
)
import numpy as np


def marks(line, lab):
    # The only data retained are local display values at an event,
    # its detector address, label and value. No shared array position.
    out = {}
    for x in (LEFT, RIGHT):
        h = line[x]

        def record(k):
            hits = lab[:, h, :][lab[:, h, k] != 0]
            need(len(hits) <= 1, "duplicate")
            return int(hits[0, k]) if len(hits) else None

        out[x] = {k: record(k) for k in DISPLAY}
    return out


def units(m):
    l, r = m[LEFT], m[RIGHT]
    need(None not in (l[RISING], l[SENT], r[RISING], r[SECOND]), "missing calibration")
    return l[RISING] - l[SENT], r[RISING] - r[SECOND]


def strip(m):
    a, b = units(m)
    need(a > 0 and b > 0, "calibration")

    def difference(x, k1, k2, gain):
        t1 = m[x][k1]
        t2 = m[x][k2]
        return Fraction(t2 - t1, gain) if t1 is not None and t2 is not None else None

    def flashes(i):
        return (
            difference(LEFT, FLASH + i, FLASH + i + 1, a),
            difference(RIGHT, FLASH + i, FLASH + i + 1, b),
        )

    x = difference(LEFT, SENT, ECHO, a)
    y = difference(RIGHT, SECOND, LAST, b)
    w = difference(LEFT, LATER, AGAIN, a)
    z = difference(RIGHT, PING, REPLY, b)
    if None not in (x, y, w, z):
        need(x - z == y - w and z == 0 and w == 1, "echo asymmetry")
    return [flashes(i) for i in range(TO_SOURCE - FLASH - 1)], (x, y, w, z)


def predict(first, span=None):
    if None in first:
        return
    f, b = first
    need(f >= b > 0, "direction")
    area = f * b
    need(area.denominator == 1, "meter resolution")
    r = isqrt(area.numerator)
    need(r * r == area, "rest estimate not integral")
    length = f - b
    n = span / length if length and span else None
    if n is not None:
        need(n.denominator == 1, "noninteger mirror")
    return dict(
        period=r,
        positive=f,
        negative=b,
        mirror=length,
        paid=f - r,
        refund=r - b,
        work=f + b - 2 * r,
        cycles=n,
    )


def unique(a, k):
    row = a[:, :, k]
    hits = np.argwhere(row)
    need(len(hits) <= 1, "multiplicity")
    return int(row[tuple(hits[0])]) if len(hits) else 0


def distance(raw):
    a, b = units(raw)
    l, r = raw[LEFT], raw[RIGHT]
    if None in (l[MIRROR_BACK], l[SOURCE_BACK], r[SOURCE_OTHER], r[MIRROR_OTHER]):
        return None
    d = Fraction(l[MIRROR_BACK] - l[SOURCE_BACK], a)
    q = Fraction(r[SOURCE_OTHER] - r[MIRROR_OTHER], b)
    need(d == q > 0, "two ranges")
    return d


def score(info, lab):
    line = longest(info["neighbors"])
    raw = marks(line, lab)
    if raw[0][RISING] is None:
        return dict(status="no opening")
    view, echo = strip(raw)
    span = distance(raw)
    # Earlier flashes, absolute marks and all intervention settings are absent.
    guess = predict(view[2], span)
    if guess is None:
        if unique(lab, ARRIVE):
            need(
                unique(lab, ARRIVE) == 2 and unique(lab, BANK_IN) == 0,
                "spurious response",
            )
            need(view[0][0] == view[0][1] and view[0] == view[1], "no rest")
            if None not in echo:
                need(unique(lab, WORK) == unique(lab, REFUND), "refused transfer")
                need(unique(lab, OUT_A) == unique(lab, OUT_B) == view[0][0], "capture")
                return dict(
                    status="refused" if unique(lab, REJECT) else "rest", echo=echo
                )
        return dict(status="short", echo=echo)
    first, second = view[:2]
    r = guess["period"]
    need(first == second == (r, r), "rest")
    activated = unique(lab, ACCEPT)
    released = unique(lab, ARRIVE)
    momentum = guess["mirror"]
    gain = unique(lab, WORK) - unique(lab, REFUND)
    if activated and momentum:
        need(unique(lab, WORK) == guess["paid"], "work")
    if (
        activated
        and momentum
        and released
        and span
        and all(v is not None for v in echo)
    ):
        n = int(guess["cycles"])
        need(2 * n + 2 == released and 2 * n + 2 < len(view) + 1, "carried count")
        x = unique(lab, BANK_IN)
        need(momentum == x, "momentum")
        need(
            x > gain > 0 and (x * x - gain * gain) == 4 * gain * r, "other measurement"
        )
        for i in range(2, 2 + 2 * n):
            target = view[2] if i < 2 + n else view[2][::-1]
            for got, want in zip(view[i], target):
                if got is not None:
                    need(got == want, "flash")
        if all(v is not None for pair in view[: 2 + 2 * n] for v in pair):
            need(gain == guess["work"], "net work")
            need(unique(lab, BANK_OUT) == x, "mirror")
            need(
                unique(lab, OUT_A) == guess["positive"]
                and unique(lab, OUT_B) == guess["negative"],
                "release",
            )
            duration = (guess["positive"] + guess["negative"]) * n
            need(
                (2 * r * n) ** 2 + (momentum * n) ** 2 == duration**2, "moving interval"
            )
            return dict(
                status="full",
                echo=echo,
                rest=2 * r,
                length=span,
                n=n,
                elapsed=duration,
                carried=2 * r * n,
                work=gain,
                mirror=x,
                release=[unique(lab, OUT_A), unique(lab, OUT_B)],
            )
    return dict(status="partial", echo=echo, rest=2 * r, mirror=momentum)
