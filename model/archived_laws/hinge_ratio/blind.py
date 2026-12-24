"""All possible first arrivals under the declared single-switch preparation."""

from flint import fmpq as Q
import numpy as np

from ..hinge.packet_clock.field import unfold
from . import patch, patch_read, phase


def ideal(screen, chart):
    """From the preparation alone, with no supplied release."""
    result = {}
    for i, (x, y, side, turn, d) in chart.items():
        if d == 10:
            continue
        signs = []
        local = patch.v if side else patch.u
        other = patch.u if side else patch.v
        for k, j in enumerate(screen.across[i]):
            a, b = chart[j][:2]
            polarity = -1 if (k + turn) % 3 == 2 and x % 2 else 1
            signs.append(
                Q(
                    2
                    * (1 if side else -1)
                    * polarity
                    * local(int(x), int(y))
                    * other(int(a), int(b))
                )
            )
        first = np.array(signs, dtype=object)
        second = 2 + Q(-2 if side else 2, 5) * first
        result[i] = phase.templates(first, second, 9)
    return result


def response(words, delta, mean, constant):
    """Change in an unperturbed outgoing lane after the simultaneous inputs."""
    if constant:
        return Q(2, 5) * sum(delta)
    s = 1 + sum(z * (2 * x + z) for x, z in zip(words, delta, strict=True)) / 20
    incoming = sum(words)
    y = 2 * (incoming + sum(delta) + s * (5 * mean - incoming)) / (3 + 2 * s * s)
    return y - 2 * mean


def catalogue(screen, centre, turn=0):
    chart = unfold(screen, centre, 10, origin=(0, 0, 0, turn))
    distance = {int(i): row[-1] for i, row in chart.items()}
    incoming = ideal(screen, chart)
    quiet = incoming[centre]
    # The unperturbed even and odd means divided by twice their local signs.
    m = [Q(1), Q(1, 5), Q(23, 25), Q(71, 125)]
    while len(m) < 10:
        m.append(Q(46, 25) * m[-2] - m[-4])
    result = {(t, "quiet", -1): (quiet[t - 1], Q(0)) for t in range(3, 10)}
    unit = 1 << 128
    for source, d in sorted(distance.items()):
        if not 3 <= d <= 9:
            continue
        for label in ("fixed", "ratio"):
            # First arrival at each inward neighbour is minus its ordinary word.
            sends = {source: Q(-4)}
            err = Q(0)
            for t in range(1, d + 1):
                arrivals = {}
                for j, y in sends.items():
                    for k, i in enumerate(screen.across[j]):
                        if distance[i] != d - t:
                            continue
                        slot = screen.back[j, k]
                        delta = arrivals.setdefault(i, [Q(0)] * 3)
                        delta[slot] = y * incoming[i][0, slot] / 2
                if t == d:
                    break
                sends = {}
                for i, delta in arrivals.items():
                    mean = 2 * m[t] * (sum(incoming[i][0]) / 2 if t % 2 else 1)
                    value = response(incoming[i][t - 1], delta, mean, label == "fixed")
                    if label == "ratio":
                        value = Q(int((value * unit + Q(1, 2)).floor()), unit)
                    sends[i] = value
                if label == "ratio":
                    err = 5 * err + Q(1, 2 * unit)
            result[(d, label, source)] = (quiet[d - 1] + arrivals[centre], err)
    return result


def compatible(reading, error, predicted, radius):
    """Intersect the necessary inequalities for one positive gain across all lanes."""
    lo, hi = Q(0), None
    for x, p in zip(reading, predicted, strict=True):
        # g*(p-radius) <= x+error and g*(-p-radius) <= error-x.
        for a, b in ((p - radius, x + error), (-p - radius, error - x)):
            if a > 0:
                hi = b / a if hi is None else min(hi, b / a)
            elif a < 0:
                lo = max(lo, b / a)
            elif b < 0:
                return False
    return hi is None or hi > 0 and lo <= hi


def decode(table, first_two, reading, error):
    ordinary = patch_read.calibrate(first_two, error, 9)
    if any(
        not np.array_equal(table[t, "quiet", -1][0], ordinary[t - 1])
        for t in range(3, 10)
    ):
        raise ValueError("Detector calibration differs from the declared clock")
    return [
        key
        for key, (target, radius) in table.items()
        if compatible(reading, error, target, radius)
    ]
