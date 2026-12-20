"""Two counterflows pay and receive work on one live contact."""

from math import sqrt, copysign
from ..unison_tally.meters import require


def exposure(a, b, d, k, t):
    # For service t solve a r - b/r = a-b + t * (d - k x/2).
    # Opposite flows are in the ratio a r : b by reciprocal change.
    p = a - b

    def beams(g):
        c = p + t * g
        w = sqrt(c * c + 4 * a * b)
        if c >= 0:
            s = (w + c) / 2
            return s, a * b / s
        u = (w - c) / 2
        return a * b / u, u

    low = d - k * t / 2
    high = d + k * t / 2
    for _ in range(60):
        mean = (low + high) * 0.5
        f, u = beams(mean)
        x = t * ((a + f) - (b + u)) / (a + b + f + u)
        if mean > d - 0.5 * k * x:
            high = mean
        else:
            low = mean
    f, u = beams((low + high) / 2)
    return t * (a + f - b - u) / (a + b + f + u), f, u


def first(a, b, offset, voltage, q, limit):
    # End at the first event. A turn must be found even if the
    # final net transfer after the full service would lie inside.
    p = a - b
    e = a + b
    m = 2 * sqrt(a * b)
    d = q * voltage
    k = q * q
    t = limit
    event = "span"
    if k and p:
        loss = p * p / (e + m)
        root = copysign(sqrt(d * d + 2 * k * loss), p)
        g = -k * loss / (d + root) if d * p > 0 else (d - root) / 2
        if g and -p / g <= limit:
            event = "turn"
            t = -p / g
            x = -loss / g
            f = u = m / 2
    if event == "span":
        x, f, u = exposure(a, b, d, k, t)
    if x and (offset + x >= 1.0 or offset + x <= 0.0):
        event = "end"
        x = 1.0 - offset if x > 0 else -offset
        en = e + x * (d - k * x / 2)
        require(en + 1.0e-10 >= m, "can reach end")
        pn = copysign(sqrt(max(0.0, (en - m) * (en + m))), x)
        t = (en + e) * x / (p + pn)
        if pn >= 0:
            f = (en + pn) / 2
            u = a * b / f
        else:
            u = (en - pn) / 2
            f = a * b / u
    return event, t, x, f, u


def audit(a, b, offset, voltage, q, limit, trial):
    # Independently solve the positive multiplier, directly from
    # equality of the two measured work shares. No shell constraint.
    event, t, x, f, u = trial
    if event == "end":
        # Realize the fixed amount as a passive energy comparison
        # and solve between the opening and the turning point or
        # expand outward if the new voltage increases the imbalance.
        mid = q * (voltage - q * x / 2)
        need = a + b + mid * x
        turning = 0.5 * (1.0 if x > 0 else -1.0)  # half signed log interval
        from math import log, exp

        center = 0.5 * log(b / a)
        lo = 0.0
        hi = 60.0
        for _ in range(70):
            l = (lo + hi) / 2
            r = exp(center + turning * l)
            if a * r + b / r > need:
                hi = l
            else:
                lo = l
        r = exp(center + turning * (hi + lo) / 2)
        checktime = x * (a * r + b) / (a * r - b)
        require(abs(checktime - t) < 1.0e-7, "endpoint time")
    else:
        lo = 1.0e-13
        hi = 1.0e13
        for _ in range(115):
            r = (lo + hi) / 2
            # The rightward share of the service is a*r/(a*r+b).
            displaced = t * (a * r - b) / (a * r + b)
            rightward = (t + displaced) / 2
            if (r - 1) * a > rightward * q * (voltage - q * displaced / 2):
                hi = r
            else:
                lo = r
        r = (lo + hi) / 2
        require(abs(t * (a * r - b) / (a * r + b) - x) < 1.0e-8, "same transfer")
    require(max(abs(a * r - f), abs(b / r - u)) < 1.0e-7, "reciprocal replay")
    if event == "turn":
        require(abs(f - u) < 1.0e-9, "turn")
    if event == "span":
        require(t == limit, "time")
    require(
        -1.0e-10 <= offset + x <= 1 + 1.0e-10 and 0 < t <= limit + 1.0e-9, "admissible"
    )
    require((a - b) * (f - u) >= -1.0e-9, "no missed turn")
    return trial
