"""An impulse, two unsigned speed ratios and no absolute duration."""

from fractions import Fraction as F
from collections import Counter
from .meters import require


def weigh(f, g, v0, v1):
    """Return all compatible (energy, signed momentum, squared rest reading)."""
    if not (f > 0 and g > 0 and 0 <= v0 < 1 and 0 <= v1 < 1):
        return set()
    w, i = f - g, f + g
    out = set()
    for u in (-v0, v0):
        if w <= i * u:
            continue
        e = F(2 * f * g) / (w - i * u)
        p = e * u
        if e + w > 0 and abs(p + i) == v1 * (e + w):
            out.add((e, p, e * e - p * p))
    return out


def classical(f, g, v0, v1):
    """Does any positive mass allow this impulse and kinetic work?"""
    return any(
        y > x and 2 * (f - g) == (f + g) * (x + y) for x in (-v0, v0) for y in (-v1, v1)
    )


def forecast(impacts, speeds):
    """The terminal split is withheld. Neither strip count is an input."""
    for j, (f, g) in enumerate(impacts):
        if not f:
            continue
        ratios = speeds[j : j + 2]
        states = weigh(f, g, *ratios)
        rival = classical(f, g, *ratios)
        if len(states) != 1:
            yield j, rival, None
            continue
        e, p, sq = states.pop()
        for ff, gg in impacts[j:]:
            e += ff - gg
            p += ff + gg
        yield j, rival, (tuple(sorted(((e + p) / 2, (e - p) / 2))), sq)


def duration(work, ranges):
    """Whole periods in transit units from work and ranges only."""
    for j, w in enumerate(work):
        if w:
            e = F(ranges[j + 1] ** 2 - ranges[j] ** 2 - w * w, 2 * w)
            e -= sum(work[:j])
            return tuple(e + sum(work[:k]) for k in range(3))


def analyze(x):
    moves = x["durations"]
    impacts = x["impact"]
    tot = Counter(completed=1)
    predictions = []
    durations, distances, _ = zip(*moves)
    speeds = [F(d, t) for t, d, _ in moves]
    expected = tuple(sorted(x["terminal"])), x["m2"]
    failed = []
    for j, rival, pred in forecast(impacts, speeds):
        tot["hits"] += 1
        tot["accepted_tracks"] = 1
        tot["classical"] += rival
        if pred is None:
            tot["incompatible"] += 1
            failed.append(f"speed{j}")
            continue
        tot["fits"] += 1
        predictions.append(pred)
        good = pred == expected
        tot["both"] += good and rival
        tot["only_interval"] += good and not rival
        if not good:
            failed.append(f"impulse{j}")
        tot["failed_forecast"] += not good
        if good and not rival:
            tot["discriminates"] = 1
    if predictions:
        tot["forecast"] = 1
        if len(set(predictions)) > 1:
            tot["disagreed"] = 1
        if predictions[0] == expected:
            tot["right_first"] = 1
            if x["clock"]:
                tot["geodesic"] = 1
            if x["reading"] is None:
                tot["adds"] = 1
        else:
            tot["wrong_first"] = 1
    periods = duration([f - g for f, g in impacts], distances)
    if periods is not None:
        tot["work_tracks"] = 1
        if periods == durations:
            tot["time_prediction"] = 1
        else:
            failed.append("time")
            tot["time_miss"] = 1
        if x["clock"]:
            require(periods == durations, "work and time on a direct path")
            tot["direct_time"] = 1
    if x["clock"] and x["rest"] and any(distances):
        t0 = durations[distances.index(0)]
        tot["stationary_and_moving"] = 1
        for t, d in zip(durations, distances):
            if d:
                require(t * t - d * d == t0 * t0, "interval")
                tot["interval_legs"] += 1
                tot["constant_period"] += int(t == t0)
    return tot, failed
