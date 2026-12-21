"""Separate a relative step across 0→1 from three locally delayed rates."""

from math import atan2, sqrt, pi
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.free_age import resolve
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same
from . import axial

RECEIPT = Path(__file__).with_suffix(".json")
DELAYS = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1))
NATIVE = (0.0, 0.0, 0.0, 0.0)
# A directional step hidden by compensating changes of the local clocks.
COMPENSATED = (0.23, -0.13, -0.4, 0.7)


def experiment(sign, hold, delays, control):
    sim = axial.opening(sign, 1)
    weight = 1.0
    h = 0
    counts = [0, 0, 0]

    def ask(op, expected, interval=None):
        nonlocal weight
        n = len(sim.actors(op))
        if interval is not None:
            # Controls alter the relative phase only on these selected
            # positive ready branches before the next reading.
            assert h in sim.actors(op)
            counts[interval] += 1
            if control[interval]:
                sim.hands[h, 1:3] *= np.exp(-1j * control[interval])
        rec, a = sim.compare(op, Branch((0,) * n))
        assert rec["outcome"] == expected
        if interval is not None:
            q = rec["before"]["reserve2"][sim.actors(op).index(h)]
            assert (h, q) == ((0, 7), (1, 6), (1, 7))[interval]
        weight *= np.prod([x["probabilities"][0] for x in a[:n]])
        if len(a) > n:
            assert a[-1]["answer"] == 4
            weight *= a[-1]["probabilities"][4]
        return rec

    ask(event(sim, (0, 6), int(sign > 0)), "odd")
    if delays[0]:
        ask(law.Opportunity("face", 5, 0), "stable", 0)
    ask(event(sim, (0, 1), int(sign < 0)), "odd", 0)
    h = 1
    if control[3]:
        sim.hands[h, 1:3] *= np.exp(-1j * control[3])
    if delays[1]:
        ask(law.Opportunity("face", 0, 0), "stable", 1)
    ask(event(sim, (0, 6), 1, "reserve"), "transferred")
    ask(event(sim, (0, 1), 0, "reserve"), "transferred", 1)
    if delays[2]:
        ask(law.Opportunity("face", 1, 0), "stable", 2)
    if hold:
        ask(event(sim, (0, 1), int(sign < 0)), "odd", 2)
    else:
        ask(law.Opportunity("face", 1, 0), "stable", 2)
    r = ask(event(sim, (1, 2), int(sign > 0)), "odd", 2)
    assert r["before"] == r["after"]
    assert counts == [1 + delays[0], 1 + delays[1], 2 + delays[2]]
    ready = axial.price_calibration.next_ready(sim, h)
    if control == NATIVE:
        for bit in (0, 1):
            axial.finish(sim, sign, 0.0, bit, ready)
    return dict(admission=float(weight), ready=ready)


def angle(z):
    return atan2(z.imag, z.real)


def invert(sign, delays, rows, rates, forecast=None):
    # No temporal phase, price-slope parameter or stop tag enters the solve.
    p0, p1, _ = rates["7"]
    g, e, _ = rates["6"]
    attenuation = sqrt(p0 / p1) ** (3 + delays[0] + delays[2]) * sqrt(g / e) ** (
        1 + delays[1]
    )
    u = law.pulse(0, sign * pi / 6)[:3, :3]
    t = law.pulse(1, -sign * pi / 6)[:3, :3]
    M = []
    y = []
    for v, r in zip((t @ u[:, 0], u[:, 0]), rows, strict=True):
        a = attenuation * u[0, 0] * v[0]
        b = u[0, 1:] @ v[1:]
        n = (attenuation * abs(v[0])) ** 2 + sum(abs(v[1:]) ** 2)
        z = 2 * a.conjugate() * b
        M.append([z.real, z.imag])
        if forecast is not None:
            g_out = (abs(a) ** 2 + abs(b) ** 2 + (z * forecast.conjugate()).real) / n
            assert abs(p1 - (p1 - p0) * g_out - r["ready"]) < 1e-12
        y.append(n * (p1 - r["ready"]) / (p1 - p0) - abs(a) ** 2 - abs(b) ** 2)
    x, y = np.linalg.solve(M, y)
    assert abs(x * x + y * y - 1) < 1e-11
    assert np.linalg.cond(M) < 4.29
    assert np.linalg.svd(M, compute_uv=False)[-1] > 0.030 and p1 - p0 > 0.051
    return complex(x, y)


def panel(sign, control, rates):
    rows = []
    z = []
    for delays in DELAYS[:4]:
        pair = [experiment(sign, hold, delays, control) for hold in (False, True)]
        z.append(invert(sign, delays, pair, rates))
        rows.append(dict(delays=list(delays), face_hold=pair, angle=angle(z[-1])))
    q0, q1, q2 = [w / z[0] for w in z[1:4]]
    offset = z[0] / (q0 * q1 * q2**2)
    forecast = z[0] * q0 * q1 * q2
    delays = DELAYS[-1]
    pair = [experiment(sign, hold, delays, control) for hold in (False, True)]
    actual = invert(sign, delays, pair, rates, forecast)
    rows.append(dict(delays=list(delays), face_hold=pair, angle=angle(actual)))
    assert abs(forecast - actual) < 1e-11
    return dict(
        sign=sign,
        changes=list(control),
        rows=rows,
        inferred=list(map(angle, (q0, q1, q2, offset))),
        held=angle(forecast),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    rates = resolve.calibration()
    out = []
    for sign in (1, -1):
        reference = panel(sign, NATIVE, rates)
        altered = panel(sign, COMPENSATED, rates)
        assert same(reference["rows"][0], altered["rows"][0])
        assert abs(reference["held"] - altered["held"]) > 0.29
        expected = np.array([1 / 16, 1 / 16, 1 / 16, 0])
        for r in (reference, altered):
            assert (
                np.max(abs(np.array(r["inferred"]) - expected - r["changes"])) < 1e-11
            )
            out.append(r)
    return dict(sharp=rates, tests=out)


if __name__ == "__main__":
    result = collect()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(result, indent=2) + "\n")
    assert same(result, json.loads(RECEIPT.read_text()))
    for r in result["tests"]:
        print(r["sign"], r["inferred"], r["held"])
