"""Infer the exchange and electric coefficients from the early D return rates."""

import json

import numpy as np
from scipy.linalg import expm

from ......openwave.row_23 import star_lines as native
from ...read import Unresolved, intersects
from . import T, pulse

iv = pulse.meter.iv
bounds = pulse.meter.bounds
EPS = 1e-8


def principal(x):
    if x.a <= -1 or x.b >= 1:
        raise Unresolved("No interior fringe angle")
    return iv.atan2(iv.sqrt(1-x**2), x)


def phase(x, g):
    nu = iv.sqrt(x**2+g**2)
    return 2*x+4*iv.atan2(x*iv.sin(nu), nu*iv.cos(nu))


def inverse(phi, g):
    """Enclose all solutions over the signed short branch by monotonicity in x."""
    left, right = iv.mpf("-.1"), iv.mpf(".1")
    if phase(left, g).a > phi.b or phase(right, g).b < phi.a:
        raise Unresolved("Electric phase out of range")
    limits = []
    for lower in (True, False):
        a, b = left, right
        for _ in range(50):
            mid = (a+b)/2
            y = phase(mid, g)
            if (y.b < phi.a if lower else y.a <= phi.b):
                a = mid
            else:
                b = mid
        limits.append(a.a if lower else b.b)
    return iv.mpf(limits)


def infer(rates):
    table = np.asarray(rates)
    if (table.shape != (4, 2) or not np.isfinite(table).all()
            or np.min(table) < 0 or np.max(table) > 1):
        raise ValueError("Require calibrated probabilities at D2 and D5")
    error = iv.mpf([-EPS, EPS])
    start, early = [[iv.mpf(float(x))+error for x in col] for col in table.T]
    lo, hi = max(x.a for x in start), min(x.b for x in start)
    if lo > hi:
        raise Unresolved("Incompatible first returns")
    p = iv.mpf([lo, hi])
    lost = 1-p
    if not .49 < lost.a <= lost.b < .51:
        raise Unresolved("Outside the two-angle window")
    symmetric = (6*early[0]-early[2])/5
    alternating = 3*early[3]-2*early[1]
    base = p**2*(1+lost**2)
    angles = [principal((base-t)/(2*lost*p**2)) for t in (symmetric, alternating)]
    g = (angles[0]+angles[1])/4
    phi = (angles[1]-angles[0])/2
    if not .7 < g.a <= g.b < 1:
        raise Unresolved("Incompatible exchange angle")
    x = inverse(phi, g)
    nu = iv.sqrt(g**2+x**2)
    if not intersects(bounds(lost), bounds((g*iv.sin(nu)/nu)**2)):
        raise Unresolved("Reconstructed exchange misses D2")
    return dict(exchange=bounds(g), chi=bounds(x/4), speed=bounds(iv.sin(g)/2),
                rest=bounds(T*g*pulse.least_link()/4))


def predict(g, chi, probe, j, odd):
    """Read D at the stopping time, allowing arbitrary calibrated g and chi."""
    jump = 4 if probe == 5 else 1
    readings = np.array([jump-3, 1+j, 1-j])
    costs = chi*((readings-jump)**2-readings**2)
    sweep = np.eye(4)
    for k in range(3):
        current = np.diag(np.r_[costs, 0.])
        for h in range(3):
            current[h, h] += g if h == k else (2*g if odd else 0)
        current[3, 3] = g
        current[k, 3] = current[3, k] = -g
        sweep = expm(-1j*current) @ sweep
    return np.array([abs(np.linalg.matrix_power(sweep, n)[0, 0])**2 for n in range(1, 24)])


def compare(trial, unit):
    g, chi = np.array(unit["exchange"]), np.array(unit["chi"])
    # Per visit operator norm bound, then twice the state distance for a probability.
    per_visit = np.ptp(g)+8*np.ptp(chi)
    limits = 6*np.arange(3, 24)*per_visit+5*EPS+1e-11
    sectors = native.READER[::2] @ np.asarray(trial["conditional"])[:, 2:]
    checks = []
    for odd, data in enumerate(sectors):
        expected = predict(g.mean(), chi.mean(), trial["probe"], trial["j"], odd)[2:]
        errors = abs(data-expected)
        checks.append(dict(misses=int(sum(errors > limits)), maximum=float(max(errors))))
    return dict(checks=checks, allowance=float(limits[-1]))


def report():
    saved = json.loads(native.OUT.read_bytes())
    if (saved["holders"]["D"] != 1549354381 or saved["visits"] != list(range(2, 69, 3))
            or saved["manifest_sha256"] !=
            "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"):
        raise ValueError("Unexpected star records")
    cases = saved["cases"]
    unit = infer(np.array(cases["lower"]["conditional"])[:, :2])
    held = {name: compare(case, unit) for name, case in cases.items()}
    source = pulse.pinned()
    return dict(unit=unit, held=held,
                agreement={k: bool(intersects(v, source[k])) for k, v in unit.items()})


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
