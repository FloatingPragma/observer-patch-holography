"""Infer constant curvature from two echoes and predict a third return.

All bounds use the central clock only. The trajectory generators at the end
supply analytic and numerical controls, never measurements on the archive.
"""

from fractions import Fraction as F
from math import asinh, atanh, ceil, exp, floor, sin, sinh, sqrt

from scipy.integrate import solve_ivp
from scipy.optimize import brentq

TICK = F(1, 2**38)
SEND = (0.075, 0.15, 0.30)
SCALE = 10**10
EPS = F(1, 10**21)


def sine(k, x):
    if not k:
        return x
    a = sqrt(abs(k))
    return (sinh if k > 0 else sin)(a * x) / a


def enclosure(k, x, upper):
    """Enclose the generalized sine by rational arithmetic."""
    assert isinstance(k, F) and isinstance(x, F)
    assert abs(k) <= 2 and 0 < x <= 1
    total = term = x
    for n in range(1, 12):
        term *= k * x**2 / (2 * n * (2 * n + 1))
        total += term
    return total + (EPS if upper else -EPS)


def candidate(func, a, b, upper):
    # The floating search proposes endpoints. Only the exact sign checks
    # in the caller establish the enclosure.
    z = brentq(func, a, b, xtol=1e-14)
    return F(ceil(z * SCALE) + 1 if upper else floor(z * SCALE) - 1, SCALE)


def estimate(tape, tick=TICK):
    """Two integer pairs from a clock whose launch is recorded as zero."""
    (s, a), (t, b) = tape
    u, y, v, z = [i * tick / 2 for i in (s + a, a - s, t + b, b - t)]
    assert 0 < y - tick and y + tick < u - 2 * tick
    assert 2 * tick < z - y < v - u - 6 * tick and v + 2 * tick < 1
    ks = []
    for high in (False, True):
        step = tick if high else -tick
        args = (z + step, u + 2 * step, y - step, v - 2 * step)

        def check(k, args=args):
            i, j, l, m = [sine(k, float(r)) for r in args]
            return i * j - l * m

        k = candidate(check, -2, 2, high)
        i, j, l, m = [
            enclosure(k, r, side)
            for r, side in zip(args, (high, high, not high, not high), strict=True)
        ]
        assert i * j < l * m if high else i * j > l * m
        ks.append(k)
    # S is increasing in each argument on this domain.
    speeds = []
    for high in (False, True):
        step = tick if high else -tick
        value = enclosure(ks[high], y + step, high) / enclosure(
            ks[not high], u - 2 * step, not high
        )
        speeds.append(F((ceil if high else floor)(value * SCALE), SCALE))
    assert 0 < speeds[0] <= speeds[1] < 1
    return tuple(ks), tuple(speeds)


def predict(box, send, tick=TICK):
    """Enclose the held return timestamp, including its eventual rounding."""
    bounds = []
    for high, (k, speed) in enumerate(zip(*box, strict=True)):
        s = send * tick + (2 if high else -2) * tick

        def gap(r, k=float(k), speed=float(speed), s=float(s)):
            return sine(k, r) - speed * sine(k, r + s)

        r = candidate(gap, 0, float(1 - s), high)
        diff = enclosure(k, r, not high) - speed * enclosure(k, r + s, high)
        assert diff > 0 if high else diff < 0
        # Recorded return minus recorded send has at most two ticks of error.
        bounds.append(send * tick + 2 * r + (2 if high else -2) * tick)
    return tuple(bounds)


def exact(k, speed, send):
    """Synthetic constant-curvature return to one time stamp."""
    if not k:
        return send * (1 + speed) / (1 - speed)
    return send + 2 * brentq(
        lambda r: sine(k, r) - speed * sine(k, r + send), 0, 1 - send
    )


def delayed(k, speed, send):
    """Flat mirror with a programmed positive proper wait, an adverse control."""
    gamma = 1 / sqrt(1 - speed**2)
    free = exact(0, speed, send)
    wait = (exact(k, speed, send) - free) / (gamma * (1 + speed))
    assert wait > 0
    return free + wait * gamma * (1 + speed)


def accelerated(k, speed, send):
    """Flat mirror with a velocity-changing trajectory and zero initial acceleration."""
    h = sqrt(k)
    t = brentq(lambda t: t - asinh(speed * sinh(h * t)) / h - send, 0, 1)
    return 2 * t - send


def free_static(k, speed, send, quartic=0):
    """Integrate a different radial free-flight problem, using areal coordinate."""

    def rhs(_, vals):
        x = vals[0]
        f = 1 - k * x**2 + quartic * x**4
        v = sqrt(1 - (1 - speed**2) * f)
        return f * v, v

    def arrives(t, vals):
        return t - vals[1] - send

    arrives.terminal = True
    result = solve_ivp(
        rhs, (0, 1), [0, 0], method="DOP853", events=arrives, rtol=2e-13, atol=1e-15
    )
    assert result.status == 1
    return 2 * result.t_events[0][0] - send


def controls(tick=TICK, speed=0.5):
    rapid = atanh(speed)
    answers = {}
    for t in SEND:
        frames = {
            "flat": exact(0, speed, t),
            "positive": exact(1, speed, t),
            "negative": exact(-1, speed, t),
            "product_first": exact(1.5, speed, t),
            "product_second": exact(0, speed, t),
            "isotropic_same_mean": exact(0.5, speed, t),
            "constant_wait": exact(0, speed, t) + 0.0002 * exp(rapid),
            "constant_acceleration": exp(2 * rapid) * t / (1 - 0.02 * exp(rapid) * t),
            "quartic": free_static(1, speed, t, 2),
            "mimic_motion": accelerated(1, speed, t),
            "mimic_wait": delayed(1, speed, t),
        }
        for name, answer in frames.items():
            answers.setdefault(name, []).append([round(t / tick), round(answer / tick)])
    return answers


def report():
    book = {}
    for name, records in controls().items():
        box = estimate(records[:2])
        first, last = predict(box, records[2][0])
        stamp = records[2][1] * TICK
        book[name] = {
            "pairs_in_ticks": records,
            "curvature": list(map(float, box[0])),
            "speed": list(map(float, box[1])),
            "third_return": [float(first), float(last)],
            "held": float(stamp),
            "inside": first <= stamp <= last,
        }
    return book


# Paths are read from left to right. Capitals use a stored response backwards.
U = "ABab"
W = "B" + U + "b"
WORDS = (U + W, W + U)


def relaunch(k, tick=F(1, 2**26)):
    """Generate flexible bracketing queries. No exact clock matches required."""
    from math import atan, tan, tanh

    assert k in (-1, 0, 1)

    def step(letter, t):
        start, slope = (0, 1.5) if letter.lower() == "a" else (0.1, 2.5)
        assert t > start
        if letter.isupper():
            slope = 1 / slope
        if k == 0:
            return start + slope * (t - start)
        f, inv = (tanh, atanh) if k > 0 else (tan, atan)
        return start + 2 * inv(slope * f((t - start) / 2))

    tapes = []
    for word in WORDS:
        for side in (-1, 1):
            time = 0.6
            rows = []
            for letter in word:
                stamp = time + side * float(6 * tick)
                time = step(letter, stamp)
                pair = [round(s / tick) for s in (stamp, time)]
                rows.append(
                    [letter.lower(), *(pair[::-1] if letter.isupper() else pair)]
                )
            tapes.append(rows)
    return {"origin": round(0.6 / tick), "chains": tapes}


def ordinal(data, error=1):
    """1 or -1 excludes every time-relabelled free flat record, 0 is silent."""
    bounds = []
    for word, i in zip(WORDS, (0, 2), strict=True):
        ends = []
        for chain, side in zip(data["chains"][i : i + 2], (-1, 1), strict=True):
            stamp = data["origin"]
            for letter, (name, send, receive) in zip(word, chain, strict=True):
                assert name == letter.lower() and send + 2 * error < receive
                source, dest = (receive, send) if letter.isupper() else (send, receive)
                if side * (source - stamp) <= 2 * error:
                    raise ValueError("No strict bracket for this comparison")
                stamp = dest
            ends.append(stamp + side * error)
        assert ends[0] < ends[1]
        bounds.append(ends)
    (left, right), (a, b) = bounds
    return int(left > b) - int(right < a)


def ordinal_control():
    return {
        str(k): {"order": ordinal(records), "pairs": records}
        for k in (-1, 0, 1)
        for records in (relaunch(k),)
    }
