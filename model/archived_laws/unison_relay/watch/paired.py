"""Compare two collision detectors to the electric readings on their own paths."""

import json
from flint import acb, arb, ctx
import numpy as np

from ...unison_reply import front, packet
from . import detour_runs as runs
from .phase_math import ledger
from .phase_test import bracket, bounds, infer

OUT = runs.HERE / "paired.json"
HANDS = {"D": 11, "V": 1}
POL = (-1, 0, 1)


def crossings(i, t, h):
    """Directed uses of links, including the exchange on the last contact."""
    mesh = front.field.layout(i)
    lookup = {tuple(ends): e for e, ends in enumerate(mesh.pair)}
    f = front._gains(mesh, front._words(i), t["lab"])
    location = dict(HANDS)
    signs = {who: np.zeros_like(f) for who in HANDS}
    for k, lab in enumerate(t["lab"]):
        for a, b in front._contacts(lab):
            e = lookup[a, b]
            if f[k, e]:
                for who, site in location.items():
                    if site == a or site == b:
                        signs[who][k, e] = 1 if site == a else -1
                        location[who] = b if site == a else a
        if any(bool(h[k, site]) != (k == runs.T - 1) for site in location.values()):
            raise ValueError("premature read or missing detector")
    if location != {"D": 5, "V": 15}:
        raise ValueError("wrong detectors")
    return signs


def meters():
    """Read the paths and check repeatability before extracting phase estimates."""
    paths, visits, values = {}, {}, {}
    count = 0
    for case, (name, (i, t, h)) in zip(runs.cases(), runs.load(), strict=True):
        key, route, q, _, _, _ = case
        if key != name:
            raise ValueError("receipt")
        runs.validate(i, t, h, route, q)
        path = ledger(i, t, runs.belt.SIDE)
        if paths.setdefault(route, path) != path:
            raise ValueError("changed crossing moment")
        for who, use in crossings(i, t, h).items():
            np.testing.assert_array_equal(visits.setdefault((route, who), use), use)
        readings = (t["close"], (t["lo"] + t["hi"]) / 2)
        prev = values.setdefault((route, q), readings)
        np.testing.assert_array_equal(prev, readings)
        count += 1
    if count != 504:
        raise ValueError("incomplete")
    # Direct links on 10 have no accumulated phase during these extra steps.
    for who in HANDS:
        change = np.zeros_like(visits[0, who])
        if who == "D":
            change[1:3, 10] = [1, -1]
        np.testing.assert_array_equal(visits[1, who] - visits[0, who], change)
    if runs.belt.W[10] != 0:
        raise ValueError("detour on cut")
    for route in (0, 1):
        p0, m0 = values[route, 0]
        for q in (-1, 1):
            p, m = values[route, q]
            np.testing.assert_allclose(p - p0 - q * runs.belt.W, 0, atol=1e-10)
            np.testing.assert_allclose(m[1:] - m0[1:] - q * runs.belt.W, 0, atol=1e-10)
    return paths, visits, values


def predict(readings, visits, who, target, base):
    """Paired differences, never the hidden transport, contact force or hand."""
    p, m = readings[target]
    p0, m0 = readings[base]
    d = visits[target[0], who]
    # At write k use all previous closes or midpoint readings on writes 2..k.
    np.testing.assert_allclose(p[:-1] - p0[:-1], m[1:] - m0[1:], atol=1e-10, rtol=0)
    np.testing.assert_array_equal(m[0], m0[0])
    close = -5 * float(np.sum(d[1:] * np.cumsum(p[:-1] - p0[:-1], axis=0))) / 18
    opening = -5 * float(np.sum(d[1:] * np.cumsum(m[1:] - m0[1:], axis=0))) / 18
    return dict(close=close, midpoint=opening)


def phase(m):
    return acb(0, arb(-5 * m) / 18).exp()


def first_pair(raw, route, home):
    """Infer the signed phase from two initial phases. Check the two reserved ones."""
    first = {(q, j): raw[route, q, home, j] for q in POL for j in (0, 1)}
    factor, _, held = infer(first)
    compatible = [m for m in range(1 - runs.T, runs.T) if factor.overlaps(phase(m))]
    forecasts = {}
    for (q, j), predicted in sorted(held.items()):
        actual = bracket(raw[route, q, home, j])
        if not predicted.overlaps(actual):
            raise ValueError(("reserved setting", route, home, q, j))
        forecasts[f"{q},{j}"] = bounds(predicted)
    return factor, dict(
        phase=bounds(factor.arg()), compatible=compatible, forecasts=forecasts
    )


def contrast(raw, route, home, q):
    p, h, n, k = [bracket(raw[route, q, home, j]) for j in range(4)]
    return acb(p - n, k - h)


def even(raw, route, home, m):
    """The even probability contribution of an odd phase, and a separate clock."""
    p = {(q, j): bracket(raw[route, q, home, j]) for q in POL for j in range(4)}
    observed, residual, clock = [], [], []
    for j in range(4):
        y = (p[1, j] + p[-1, j]) / 2 - p[0, j]
        expected = (phase(m).real - 1) * (p[0, j] - p[0, (j + 2) % 4]) / 2
        observed.append(y)
        residual.append(y - expected)
    for j in (0, 1):
        clock.append(5 * (observed[j] + observed[j + 2]))
    if any(not x.contains(0) for x in residual + clock):
        raise ValueError("unexplained polarity-even difference")
    return dict(
        probability=[bounds(x) for x in observed],
        minus_phase_prediction=[bounds(x) for x in residual],
        opposed_cosine=[bounds(x) for x in clock],
    )


def comparison(z, predicted):
    if not abs(z).contains(1):
        raise ValueError("changed visibility")
    for x in predicted.values():
        if not z.arg().contains(x):
            raise ValueError("meter missed the phase")
    return dict(measured=bounds(z.arg()), predicted=predicted)


def transfer(direct, predicted):
    """Forecast the four signed thresholds without any detour sign as input."""
    p, h, n, k = [bracket(raw) for raw in direct]
    centre = ((p + n) / 2).intersection((h + k) / 2)
    phase_change = arb(predicted["close"], 1e-10)
    if not phase_change.contains(predicted["midpoint"]):
        raise ValueError("inconsistent meter paths")
    shifted = acb(p - n, k - h) * acb(0, phase_change).exp()
    return [
        centre + x / 2
        for x in (shifted.real, -shifted.imag, -shifted.real, shifted.imag)
    ]


def analyse(raw, paths, visits, readings):
    cut, difference, detour = {}, {}, {}
    for route in (0, 1):
        path = paths[route]
        row, factors = {}, {}
        for who, home in HANDS.items():
            m = path[who]["M"]
            factors[who], estimate = first_pair(raw, route, home)
            if estimate["compatible"] != [m]:
                raise ValueError("ambiguous or incompatible current")
            base = contrast(raw, route, home, 0)
            changes = {}
            for q in (-1, 1):
                measured = contrast(raw, route, home, q) / base
                prediction = predict(readings, visits, who, (route, q), (route, 0))
                if not measured.overlaps(phase(q * m)):
                    raise ValueError("wrong signed phase")
                changes[str(q)] = comparison(measured, prediction)
            row[who] = dict(
                first=estimate,
                quadratures=changes,
                even=even(raw, route, home, m),
            )
        ratio = factors["V"] / factors["D"]
        if not ratio.overlaps(phase(path["J"] + path["C"])) or ratio.overlaps(
            phase(path["J"])
        ):
            raise ValueError("collision correction unresolved")
        difference[str(route)] = bounds(ratio.arg())
        cut[str(route)] = row
    for who, home in HANDS.items():
        detour[who] = {}
        for q in POL:
            prediction = predict(readings, visits, who, (1, q), (0, q))
            direct = [raw[0, q, home, j] for j in range(4)]
            trial = transfer(direct, prediction)
            missed = []
            for j, expected in enumerate(trial):
                measured = bracket(raw[1, q, home, j])
                if not expected.overlaps(measured):
                    raise ValueError("detour forecast missed")
                if not bracket(direct[j]).overlaps(measured):
                    missed.append(j)
            ratio = contrast(raw, 1, home, q) / contrast(raw, 0, home, q)
            detour[who][str(q)] = dict(
                **comparison(ratio, prediction),
                thresholds=[bounds(x) for x in trial],
                unchanged_misses=missed,
            )
    return dict(stored=cut, vacancy_minus_double=difference, detour_minus_direct=detour)


def report():
    paths, visits, readings = meters()
    raw = runs.brackets()
    with ctx.workprec(128):
        estimates = analyse(raw, paths, visits, readings)
    return dict(
        receipts=packet.digest(runs.BOOK),
        settlements=len(runs.GROUPS) * runs.DEPTH,
        paths={str(k): v for k, v in paths.items()},
        **estimates,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
