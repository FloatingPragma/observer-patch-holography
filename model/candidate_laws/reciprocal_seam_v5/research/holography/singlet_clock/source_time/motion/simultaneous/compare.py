"""Check the stop assignment against the earlier clocks on independent copies."""

import numpy as np

from .. import audit, limit
from . import decode


def earlier(level, word):
    first, last = audit.WINDOWS[level]
    seats = len(audit.read(level, "audit")["tree"]["path"]["homes"])
    bank = audit.read(level, word)
    ordinary = audit.opening(bank)
    held = limit.decode(bank, audit.read(level, "limit"), seats)[0]

    def combine(a, b):
        n = len(a)
        x = a.reshape(n, 3, 19)
        return np.concatenate((x[:, :, :2], b.reshape(n, 3, 8), x[:, :, -1:]), axis=2).reshape(n, -1)

    return tuple(combine(a, b) for a, b in zip(ordinary.window(first, last),
                                                held.window(first, last), strict=True))


def slopes(data, flight, first, last, period, seats):
    value, radius = flight.lists(period, first, last)
    speed, err = audit.velocity(value, radius, seats)
    speed, err = speed.reshape(3, 11), err.reshape(3, 11)
    sigma, ds = limit.spreads(data["moments"], data["copies"], seats)
    signed = speed[:, 2:10].reshape(3, 2, 2, 2)
    spread = err[:, 2:10].reshape(3, 2, 2, 2).sum(axis=2)
    gap = signed[:, :, 0]-signed[:, :, 1]
    return (speed[:, :2], err[:, :2], gap*sigma[:, None],
            spread*(sigma+ds)[:, None]+abs(gap)*ds[:, None]+1e-10)


if __name__ == "__main__":
    for level, period, n in ((202, 4, 18), (4, 5, 96)):
        first, last = audit.WINDOWS[level]
        data = decode.read(level)
        flight = decode.experiment(data)
        for word in ("01", "0001011"):
            ref, err = earlier(level, word)
            for shift in (0, 1):
                val, width = flight.lists(period, first, last, shift=shift)
                print(level, word, shift, val.size, np.sum(abs(val-ref) > width+err),
                      np.max(abs(val-ref)), np.max(width))
        v, e, r, w = slopes(data, flight, first, last, period, n)
        print(v, e, r, w)
