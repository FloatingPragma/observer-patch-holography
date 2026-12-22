"""Cross the impulse comparison with measured echo intervals and a return."""

from collections import Counter
from ..unison_tally.meters import require


def recoil(hits):
    """First prefix with two independent cumulative receipts, before further motion."""
    w = p = 0
    base = None
    for j, (amount, refund) in enumerate(hits):
        require((amount == 0) == (refund == 0) and refund >= 0, "refund")
        if not amount:
            continue
        w += abs(amount) - refund
        p += amount + (refund if amount > 0 else -refund)
        c = (p * p - w * w) // 2
        if base is None:
            base = w, p, c
            continue
        a, b, d = base
        det = b * w - a * p
        if det:
            energy, x = divmod(b * c - p * d, det)
            momentum, y = divmod(a * c - w * d, det)
            require(
                not (x or y) and energy > abs(momentum), "no consistent impulse scale"
            )
            return j, energy, momentum
        require(a * c == w * d and b * c == p * d, "conflicting deposits")


def propagate(energy, momentum, receipts):
    """This stage has only impulse data."""
    sq = energy**2 - momentum**2
    for amount, refund in receipts:
        yield energy, momentum
        energy += abs(amount) - refund
        momentum += amount + (refund if amount > 0 else -refund if amount < 0 else 0)
        require(energy > 0 and energy**2 - momentum**2 == sq, "changed invariant")


def evidence(track):
    legs = track["legs"]
    counts = Counter()
    if not legs:
        return counts
    events = [track["path"][0]]
    times = []
    x = 0
    for a, b, *_ in legs:
        x += a + b
        times.append(x)
        events.append(track["path"][x])
    a, b, d = legs[0][:3]
    scale = (a + b) ** 2 - d * d
    if len(legs) > 1:
        counts["duration_test"] = 1
        if all((u + v) ** 2 - r * r == scale for u, v, r, *_ in legs[1:]):
            counts["duration_pass"] = 1
        elif all(abs(u - v) == r for u, v, r, *_ in legs):
            raise ArithmeticError("clock transfer")
    shots = [(f, g) for _, _, _, f, g, *_ in legs]
    ans = recoil(shots)
    if not ans:
        return counts
    k, e, p = ans
    counts["prefix"] = 1
    predicted = list(propagate(e, p, shots))
    m2 = e * e - p * p
    require(
        all(
            (u + v, u - v) == pair
            for (u, v, *_), pair in zip(legs, predicted, strict=True)
        ),
        "motion from impulse",
    )
    if k + 1 == len(legs):
        return counts
    counts["later"] = 1
    counts["reserved_cycles"] += len(legs) - 1 - k
    if any(u == v for u, v, *_ in legs):
        counts["direct_rest"] = 1
    if any(u == v for u, v, *_ in legs[k + 1 :]):
        counts["reserved_rest"] = 1
    if (
        any(u == v for u, v, *_ in legs)
        and len({abs(p) for _, p in predicted if p}) >= 2
    ):
        counts["rest_and_two_magnitudes"] = 1
    # Positive excursions returning to a single clock after the calibration.
    for i in range(k + 1, len(legs) - 1):
        if legs[i][2] == 0:
            continue
        for j in range(i + 2, len(legs) + 1):
            if events[j] != events[i]:
                continue
            r = legs[i][2]
            home = times[j - 1] - times[i - 1]
            require(home**2 >= (j - i) ** 2 * m2 + 4 * r * r, "return violation")
            counts["later_return"] = 1
            return counts
    return counts
