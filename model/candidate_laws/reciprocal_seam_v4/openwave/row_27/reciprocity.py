"""Is the same inverse colour contrast a geometric beam area on all six paths?"""

import json
from math import exp, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from ..row_26 import prompt_balance as p
from ..consensus import area_action as a, volume_response as v

OUT = Path(__file__).with_suffix(".json")
NAMES = a.NAMES


def local(mat, i):
    return np.kron(np.eye(3**i), np.kron(mat, np.eye(3 ** (2 - i))))


def reset(rho, i, tag):
    order = [i, *[j for j in range(3) if j != i]]
    axes = order + [j + 3 for j in order]
    table = rho.reshape((3,) * 6).transpose(axes).reshape(3, 9, 3, 9)
    pair = np.trace(table, axis1=0, axis2=2)
    return (
        np.kron(tag, pair).reshape((3,) * 6).transpose(np.argsort(axes)).reshape(27, 27)
    )


def neighbours(rho, visits):
    """Replace the sender immediately before its appointment, on separate copies."""
    result = {}
    for gate, edge in zip(visits, [(1, 2), (0, 1)], strict=True):
        for i, j in [edge, edge[::-1]]:
            rates = np.zeros((2, 2))
            for ray in v.settings():
                detector = local(ray, j)
                for arm, tag in enumerate((v.MIXED, ray)):
                    trial = reset(rho, i, tag)
                    rates[0, arm] += a.mean(trial, detector) / 12
                    rates[1, arm] += a.mean(gate @ trial @ gate.conj().T, detector) / 12
            np.testing.assert_allclose(
                rates, [[1 / 3, 1 / 3], [1 / 3, 2 / 3]], rtol=0, atol=2e-14
            )
            result[f"{NAMES[i]}-{NAMES[j]}"] = float(1.5 * (rates[1, 1] - rates[1, 0]))
        rho = gate @ rho @ gate.conj().T
    return result


def contrast(rho, visits):
    rates = neighbours(rho, visits)
    long = p.measure(rho, visits)
    np.testing.assert_allclose(long, long[0, 0], atol=2e-14, rtol=0)
    rates["0-12"], rates["12-0"] = (p.b.AGES @ long).tolist()
    return rates


def check(ref, trial, error=0.0):
    e = 3 * error
    interval = {
        key: [sqrt((c - e) / (trial[key] + e)), sqrt((c + e) / (trial[key] - e))]
        for key, c in ref.items()
    }
    # Each distance is divided by its own flat-control value. The unknown
    # flat radius of 16 drops out by convexity for the inward test.
    amin = interval["0-16"][0]
    bmax = interval["0-12"][1]
    inward = interval["12-16"][0]
    zmax = interval["16-12"][1] / interval["12-16"][0]
    need = min(inward, amin) / bmax
    return dict(
        rate_error=error,
        distance_ratios=interval,
        required_min_one_minus_inverse_z=need - 1,
        available_max_one_minus_inverse_z=1 - 1 / zmax,
        excluded_margin=need - 2 + 1 / zmax,
    )


def control(t, mid=0.42, rim=0.932):
    # N=exp(t r²/2), y⁻²=1+2t r² solves the zero radial stress identity.
    def lapse(r):
        return exp(t * r * r / 2)

    integral = quad(
        lambda r: lapse(r) * sqrt(1 + 2 * t * r * r) / r**2, mid, rim, epsabs=1e-13
    )[0]
    ratios = {
        "0-16": mid / 0.42,
        "16-0": mid / 0.42 / lapse(mid),
        "0-12": rim,
        "12-0": rim / lapse(rim),
    }
    for i, j, x in [(16, 12, mid), (12, 16, rim)]:
        ratios[f"{i}-{j}"] = mid * rim * integral / (lapse(x) * 0.58)
    ref = dict.fromkeys(ratios, 0.25)
    return dict(
        t=t,
        mid=mid,
        rim=rim,
        z=lapse(rim) / lapse(mid),
        audit=check(ref, {k: 0.25 / d**2 for k, d in ratios.items()}),
    )


def run():
    visits = a.layer_matrices()
    cycle, *_ = p.c.d.setup(visits)
    branches = list(p.c.d.branches(cycle))
    _, w = p.c.prepare()
    rates = {}
    for key, weights in [("reference", w), ("uniform", p.c.RANKS / 26)]:
        rho = sum(x * b for x, b in zip(weights, branches, strict=True))
        rates[key] = contrast(rho, visits)
    exact, limited = [
        check(rates["reference"], rates["uniform"], e) for e in (0, 0.0001)
    ]
    return dict(
        source=a.check_chart(),
        contrasts=rates,
        exact=exact,
        bounded=limited,
        synthetic_flat=control(0, rim=1),
        synthetic_loaded=control(0.2),
        measured_proper_area=None,
        measured_lapse=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
