"""One negative cut. Compare an end launch with a launch inside a long path."""

from fractions import Fraction
from math import asin, log, sqrt

import numpy as np

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..internal_charge.balance import clock
from .turns import Release

RADIUS = 24
BRACKETS = {"end": (13802008686, 13802008688),
            "inside": (17454350923, 17454350925)}
SCALE = 10**11


def rate_limits():
    """Bracket pi/4 by Machin's identity with alternating rational remainders."""
    def partial(d, n):
        return sum(Fraction((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(n))

    return (4*partial(5, 14)-partial(239, 15),
            4*partial(5, 15)-partial(239, 14))


def sites(name):
    if name not in BRACKETS:
        raise ValueError("Unknown placement")
    return range(1-RADIUS if name == "inside" else 0, RADIUS)


def certify(name):
    """Test definiteness of the two truncated Jacobi matrices by exact elimination."""
    chain = sites(name)
    for upper, (g, endpoint) in enumerate(zip(rate_limits(), BRACKETS[name], strict=True)):
        pivot = None
        for j in chain:
            degree = 2 - int(j == chain[0]) - int(j == chain[-1])
            if upper and abs(j) == RADIUS-1:
                degree += 1
            q = degree*g+Fraction(abs(j)*9, PHASE_DENOMINATOR)-Fraction(endpoint, SCALE)
            pivot = q if pivot is None else q-g*g/pivot
            if upper and pivot < 0:
                # Already a negative trial direction on this leading submatrix.
                break
            if pivot <= 0:
                raise ValueError("The lower enclosure or a pivot failed")
        else:
            if upper:
                raise ValueError("Missing negative direction at the upper enclosure")
    return dict(numerators=BRACKETS[name], denominator=SCALE)


def measure(name, repeats=48):
    """Use one field flag and one randomly chosen matching of comparison flags."""
    chain = sites(name)
    labels = {j: 5 if x == 0 else 0 for j, x in enumerate(chain)}
    s = Release([(i, i+1) for i in range(len(chain)-1)], labels, [0]*(len(chain)-1))
    cap = float(max(s.electric))
    h = s.hamiltonian
    v = s.launch()
    q = np.eye(len(v))-h/(4*RATE+cap)
    x = np.linalg.matrix_power(q, repeats) @ v
    success = float(np.vdot(x, x).real)
    x /= sqrt(success)
    price = float(np.vdot(x, h @ x).real)
    width = float(np.linalg.norm(h @ x-price*x))
    kinetic = sum(float(np.linalg.norm(x-s.exchange(i) @ x)**2)/4
                  for i in range(len(s.edges)))/2
    field = float(np.vdot(x, s.electric*x).real)
    if abs(price-field-4*RATE*kinetic) > 1e-11:
        raise ValueError("The matching reader missed part of the price")
    initial = float(np.vdot(v, h @ v).real)
    refusal = (initial-success*price)/(1-success) if success < 1 else None
    return dict(accepted=success, prepared=initial, price=price, width=width,
                rejected=refusal, cap=cap, flags=[field/cap, kinetic, clock()[1][0]],
                return_rate=float(abs(x[0])**2))


def sample(trials=10_000_000, seed=619, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    error = sqrt(log(12/risk)/(2*trials))+1e-10
    rng = np.random.default_rng(seed)
    rows = {}
    for name in BRACKETS:
        row = measure(name)
        hits = rng.binomial(trials, row["flags"])
        interval = []
        for sign in (-1, 1):
            field, kinetic, neutral = np.clip(hits/trials+sign*error, 0, 1)
            interval.append(float(field*row["cap"]+4*asin(sqrt(neutral))*kinetic))
        rows[name] = dict(**row, hits=hits.tolist(), interval=interval, limit=certify(name))
    return dict(rows=rows, trials=trials, seed=seed, risk=risk, error=error)
