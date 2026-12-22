"""Detector-only phase estimate from two settings. Reserve the opposite settings."""

import json
from math import inf, nextafter
from flint import acb, arb, ctx

from ...unison_reply import packet
from . import runs
from .phase_math import ledger

OUT = runs.HERE / "phase_test.json"


def bracket(pair):
    a, b = pair
    if not (0 <= a < b <= 1 and b - a == 2**-runs.DEPTH):
        raise ValueError("incomplete threshold")
    return arb((a + b) / 2, (b - a) / 2)


def bounds(x):
    return [nextafter(float(x.lower()), -inf), nextafter(float(x.upper()), inf)]


def infer(first):
    """No gains, angles, site labels, frequency, turn count or held-out data."""
    if set(first) != {(q, j) for q in (-1, 0, 1) for j in (0, 1)}:
        raise ValueError("wrong observations")
    f = {q: acb(bracket(first[q, 0]), -bracket(first[q, 1])) for q in (-1, 0, 1)}
    plus, minus = f[1] - f[0], f[-1] - f[0]
    if plus.contains(0) or minus.contains(0):
        raise ValueError("unresolved modulation")
    factor = -plus / minus
    if not abs(factor).contains(1):
        raise ValueError("incompatible visibility")
    offset = f[0] + plus / (1 - factor)
    if not offset.real.overlaps(-offset.imag):
        raise ValueError("incompatible offsets")
    centre = offset.real.intersection(-offset.imag)
    held = {(q, j + 2): 2 * centre - bracket(raw) for (q, j), raw in first.items()}
    return factor, centre, held


def check(t, raw, path):
    first = {(q, j): value for (k, q, j), value in raw.items() if t == k and j < 2}
    factor, centre, held = infer(first)
    candidates = [
        m for m in range(1 - t, t) if factor.overlaps(acb(0, arb(-5 * m) / 18).exp())
    ]
    if candidates != [path["D"]["M"]]:
        raise ValueError(("unresolved weighted path", candidates))
    residual = []
    held_bounds = {}
    for (q, j), forecast in sorted(held.items()):
        observation = bracket(raw[t, q, j])
        if not forecast.overlaps(observation):
            raise ValueError(("withheld detector", t, q, j))
        residual.append(float(abs(forecast.mid() - observation.mid())))
        held_bounds[f"{q},{j}"] = bounds(forecast)
    return dict(
        path=path,
        phase=bounds(factor.arg()),
        modulus=bounds(abs(factor)),
        compatible_moments=candidates,
        offset=bounds(centre),
        forecasts=held_bounds,
        largest_midpoint_gap=max(residual),
    )


def report():
    paths = {}
    count = 0
    for case, (key, (i, t, h)) in zip(runs.cases(), runs.load(), strict=True):
        name, stop, q, j, _ = case
        if name != key:
            raise ValueError("receipt key")
        runs.validate(i, t, h, stop, q)
        path = ledger(i, t, runs.belt.SIDE)
        if path != paths.setdefault(stop, path):
            raise ValueError("changed path")
        count += 1
    if count != 36 * runs.DEPTH or set(paths) != {5, 6, 7}:
        raise ValueError("missing cases")
    raw = runs.brackets()
    with ctx.workprec(128):
        estimates = [check(k, raw, p) for k, p in sorted(paths.items())]
    return dict(
        receipts=packet.digest(runs.BOOK),
        settlements=count,
        calibration_settings=[0, 1],
        withheld_settings=[2, 3],
        estimates=estimates,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
