"""Sharp entropy-rate budget from local words and the independently reported bit."""

from fractions import Fraction
from itertools import product
from math import isclose, log
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from read import MASKS, main_results  # noqa: E402


def bounds(groups, targets, weights):
    """Maximize over all normalized exposure rates with |dp_i| <= p_i."""
    loss = {}
    error = Fraction(0)
    for group in groups:
        mass = sum(weights[m] for m in group)
        bits = [sum(weights[m] for m in group if targets[m] == b) for b in (0, 1)]
        error += min(bits)
        for m in group:
            loss[m] = -log(float(bits[targets[m]] / mass))
    ordered = sorted(weights, key=loss.get)
    cumulative = Fraction(0)
    for m in ordered:
        cumulative += weights[m]
        if cumulative >= Fraction(1, 2):
            median = loss[m]
            break
    sharp = sum(float(weights[m]) * abs(loss[m] - median) for m in weights)
    # A vertex of the rate box cut by sum(dp)=0 has at most one free coordinate.
    best = 0.0
    for free in weights:
        other = [m for m in weights if m != free]
        for signs in product((-1, 1), repeat=len(other)):
            rates = {m: weights[m] * sign for m, sign in zip(other, signs, strict=True)}
            rates[free] = -sum(rates.values())
            if abs(rates[free]) <= weights[free]:
                best = max(best, abs(sum(float(rates[m]) * loss[m] for m in weights)))
    assert isclose(best, sharp, abs_tol=1e-14)
    entropy = sum(float(weights[m]) * loss[m] for m in weights)
    binary = -sum(float(p) * log(float(p)) for p in (error, 1 - error) if p)
    assert sharp <= entropy + 1e-14 and entropy <= binary + 1e-14
    return str(error), sharp, entropy, binary


def main():
    if not __debug__:
        raise ValueError("Replay requires assertions")
    readings = main_results()
    targets = {0: 0, 4: 1, 8: 0, 12: 1}  # certified in main_results
    for opening, record in readings["openings"].items():
        for instrument in ("unmarked", "marked"):
            groups = next(
                row["groups"]
                for row in reversed(record[instrument])
                if row["firstEntry"] <= 130
            )
            for t in (Fraction(1, 256), Fraction(1, 4), Fraction(1, 2)):
                weights = dict(
                    zip(MASKS, (t / 2, (1 - t) / 2, (1 - t) / 2, t / 2), strict=True)
                )
                error, sharp, entropy, binary = bounds(groups, targets, weights)
                print(
                    opening,
                    instrument,
                    t,
                    error,
                    f"{sharp:.8f}",
                    f"{entropy:.8f}",
                    f"{binary:.8f}",
                )


if __name__ == "__main__":
    main()
