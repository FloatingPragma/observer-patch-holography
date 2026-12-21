"""Forecast from the first crossing and the opposite mirror's counter."""

from fractions import Fraction
from .clocks import calibrate, probe, watch, one
from .tickets import require


def estimate(p, d, t, length):
    """Integer counts. There is no packet size, mass input or filling rule."""
    require(p > 0 and length > 0 and d > t > 0 and d * d == t * t + length * length, "clock")
    E = Fraction(p * d, length)
    M = Fraction(p * t, length)
    work = E - M
    return (M, E, (p + work) / 2, (p - work) / 2, (E - p) / 2, (E + p) / 2)


def forecast(marks):
    model, r = calibrate(probe(marks, 529, False), probe(marks, 535, False))

    def time(h, x):
        scale, offset = model[h]
        return scale * x + offset

    answer = []
    for i in range(40):
        key = 1 + 12 * i
        if key + 6 not in marks:
            require(key + 2 not in marks and key + 4 not in marks, "missing mirror")
            answer.append(None)
            continue
        p = one(marks, key + 6)[2]
        home, opening, _ = one(marks, key + 2)
        arrival, ticks = min((v, c - 1) for h, v, c in marks[key + 4] if h == 3)
        delta = time(3, arrival) - time(home, opening)
        L = abs(r[home] - r[3])
        M, E, f, b, lo, hi = estimate(p, delta, ticks, L)
        values = (p, delta, ticks, L, M, E, f, b, lo, hi)
        require(all(x == int(x) for x in values), "fractional count")
        answer.append(list(map(int, values)))
    return answer


def validate(marks, answers):
    time, r = watch(marks, 529)
    _, short = watch(marks, 481)
    for i, ans in enumerate(answers):
        key = 1 + 12 * i
        count = lambda col: one(marks, key + col)[2]
        if ans is None:
            require(
                count(0) == count(11) - 1 and not any(key + j in marks for j in range(1, 10)),
                "unresolved",
            )
            continue
        p, d, c, L, M, E, f, b, lo, hi = ans
        require(f == count(0) - count(11) + 1 and b == count(3), "work")
        require(f > b > 0 and 2 * f * b == M * (f - b), "work estimate")
        require(count(8) == lo and count(9) == hi and lo + hi - f + b == M, "terminal")
        require(count(6) == p == count(10) - count(1), "beam")
        a, stamp, _ = one(marks, key + 2)
        origin = time(a, stamp)
        other = 1 - a
        trace = sorted((time(h, s) - origin, h, n - 1) for h, s, n in marks[key + 4])
        require([h for x, h, n in trace] == [3, other, 3, a], "return")
        for j, (x, h, y) in enumerate(trace, 1):
            require(x == d * j and y == c * j, "arrival")
        require(abs(short[3] - short[a]) ** 2 != d * d - c * c, "fast channel")
        for j, col in ((2, 5), (4, 7)):
            h, s, _ = one(marks, key + col)
            require((time(h, s) - origin, h) == trace[j - 1][:2], "timestamps")


def mask(saved):
    """Expose the reference comparisons, launch, first crossing and mirror total."""
    small = {
        k: v
        for k, v in saved.items()
        if 529 <= k < 541 or (1 <= k <= 480 and (k - 1) % 12 in (2, 6))
    }
    for i in range(40):
        key = 5 + 12 * i
        if key in saved:
            taps = [x for x in saved[key] if x[0] == 3]
            require(len(taps) == 2, "middle taps")
            small[key] = [min(taps, key=lambda x: x[1])]
    return small


def substitutions(saved, answers):
    """Count detectable substitutions. Equal mirror counts cannot test this."""
    small = mask(saved)
    rejected = 0
    for i, x in enumerate(answers):
        if x is None:
            continue
        donor = next((v for v in answers if v and v[0] != x[0]), None)
        if donor is None:
            continue
        altered = small.copy()
        key = 7 + 12 * i
        h, s, _ = one(altered, key)
        altered[key] = [(h, s, donor[0])]
        try:
            validate(saved, forecast(altered))
        except ValueError as exc:
            require(str(exc) in ("work", "fractional count"), "wrong rejection")
            rejected += 1
        else:
            raise ValueError("missed substitution")
    return rejected
