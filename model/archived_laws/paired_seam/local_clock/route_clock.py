"""Can split counts on fresh links predict a remote conversion reading?"""

from dataclasses import dataclass
from math import asin, ceil, cos, floor, pi, sin, sqrt

from ..reader import Band, envelope
from .coincidence import _arc


@dataclass(frozen=True)
class Reference:
    empty_once: float
    empty_twice: float
    split: float


@dataclass(frozen=True)
class Route:
    weight: Band
    advance: Band


@dataclass(frozen=True)
class Arrival:
    rate_ratio: Band
    contrast: Band
    alternatives: list[int]
    histories: list[Route]
    signed: Band


def _mix(split, error):
    """Infer 2Js from one split probability on 0 < 2Js < pi/2."""
    if not error < split < 0.5 - error:
        raise ValueError("Unresolved exchange branch")
    return Band(asin(sqrt(2 * (split - error))), asin(sqrt(2 * (split + error))))


def _reference(local, error):
    a, b = local.empty_once, local.empty_twice
    if not (-1 <= a < 1 - error and -1 <= b <= 1):
        raise ValueError("Unresolved clock reference")
    angle = _arc((1 - b - error) / (2 * (1 - a + error)) - 1,
                 (1 - b + error) / (2 * (1 - a - error)) - 1)
    if angle.low <= 0 or angle.high >= pi:
        raise ValueError("Ambiguous clock reference")
    mix = _mix(local.split, error)
    ratio = Band(angle.low / mix.high, angle.high / mix.low)
    contrast = Band((1 - a - error) / (1 - cos(angle.high)),
                    min(1.0, (1 - a + error) / (1 - cos(angle.low))))
    return ratio, contrast


def _cosine(phase):
    """Bound cos even across turns, including every interior extremum."""
    if phase.high - phase.low >= 2 * pi:
        return Band(-1, 1)
    a, b = ceil(phase.low / pi), floor(phase.high / pi)
    return envelope([cos(phase.low), cos(phase.high)] + [(-1)**k for k in range(a, b + 1)])


def unwrap(split, empty, ratio, contrast, limit, error):
    """Keep an enclosure of all angles consistent with the fresh-link records.

    Limit is a supplied upper bound in half turns of the exchange hand.
    """
    if type(limit) is not int or limit <= 0 or not -1 <= empty <= 1:
        raise ValueError("Invalid clock record or range")
    small = _mix(split, error)
    alternatives = []
    for k in range(limit):
        for mix in (Band(k * pi, k * pi) + small,
                    Band((k + 1) * pi, (k + 1) * pi) - small):
            phase = Band(mix.low * ratio.low, mix.high * ratio.high)
            predicted = envelope(1 - c * (1 - t) for c in contrast for t in _cosine(phase))
            if predicted.low <= empty + error and predicted.high >= empty - error:
                alternatives.append(mix)
    return alternatives


def predict(local, links, sender, receiver, error=0.0, *, empty_means=None, limit=None,
            other_clock=None):
    """Use one short reference and an ordered list of (left, right, split).

    The five visits may exceed a half turn in the conversion clock.
    No duration, law parameters or remote counts enter the prediction.
    """
    if not 0 <= error < 0.5:
        raise ValueError("Invalid input error")
    error += 1e-12
    ratio, contrast = _reference(local, error)
    paths = {sender: [Route(Band(1, 1), Band(0, 0))]}
    alternatives = []
    seen = set()
    if (empty_means is None) != (limit is None):
        raise ValueError("Supply both additional clock readings and a range")
    if empty_means is not None and len(links) != len(empty_means):
        raise ValueError("Missing clock readings")
    if other_clock is not None:
        other, readings = other_clock
        if empty_means is None or len(readings) != len(links):
            raise ValueError("Require both clock banks on the same links")
        other_ratio, other_contrast = _reference(other, error)
    for i, (x, y, split) in enumerate(links):
        edge = frozenset((x, y))
        if x == y or edge in seen:
            raise ValueError("Requires distinct fresh links")
        seen.add(edge)
        if empty_means is None:
            mix = _mix(split, error)
        else:
            cases = unwrap(split, empty_means[i], ratio, contrast, limit, error)
            alternatives.append(len(cases))
            if other_clock is not None:
                # The exchange hand is shared. Both calibrations compare
                # to the same split record, hence the same candidate intervals.
                allowed = unwrap(split, readings[i], other_ratio, other_contrast, limit, error)
                cases = [v for v in cases if v in allowed]
            if len(cases) != 1:
                raise ValueError(f"{len(cases)} exchange branches on {x} to {y}")
            mix = cases[0]
        # Each retained interval is inside one monotone half turn.
        p = envelope(sin(v / 2)**2 for v in mix)
        stay = Band(1 - p.high, 1 - p.low)
        turn = Band(mix.low * ratio.low, mix.high * ratio.high)

        def extend(home, prob):
            return [Route(Band(r.weight.low * prob.low, r.weight.high * prob.high),
                          r.advance + turn) for r in paths.get(home, [])]

        paths[x], paths[y] = extend(x, stay) + extend(y, p), extend(y, stay) + extend(x, p)

    total = Band(0, 0)
    for route in paths.get(receiver, []):
        cosine = _cosine(route.advance)
        total += envelope(w * (1 - c * (1 - t)) for w in route.weight
                          for c in contrast for t in cosine)
    return Arrival(ratio, contrast, alternatives, paths.get(receiver, []), total)
