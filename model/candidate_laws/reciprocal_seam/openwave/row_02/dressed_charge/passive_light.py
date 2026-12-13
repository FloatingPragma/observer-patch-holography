"""Audit passive recoil on the three measured light routes and stationary receivers."""
from fractions import Fraction
from hashlib import sha256
from functools import cache
from itertools import product
import json
from math import sin, sqrt

import numpy as np
import sympy as sp

from ..light_balance import measure as light

DIGEST = "3805cc174606dc5144b14af892abb97de165efe65ad7fb6ee3d2b8aa05956b92"
DEPTH = 1024


def source():
    raw = (light.HERE/"light.json").read_bytes()
    if sha256(raw).hexdigest() != DIGEST:
        raise ValueError("Check the new aperture and oscillator readings")
    data = json.loads(raw)
    if light.measure(data["aperture"]) != data:
        raise ValueError("Changed joint rates")
    return data["records"]


def levels(ordinary=False):
    """Rational isolating intervals for the complete 240-position comparison."""
    x = sp.Symbol("x")
    if ordinary:
        polynomial = (x-5)*(x+1)*(x**2-5)
        return [((5-Fraction(b))/2, (5-Fraction(a))/2)
                for (a, b), _ in sp.intervals(polynomial, eps=sp.Rational(1, 10**12))]
    factors = [x**2-25, x**2-1, x**2-5, (x**2+5)**2-25*x**2, (x**2+1)**2-9*x**2,
               x**4-25*x**2+125, x**4-10*x**2+5, x**4-5*x**2+5]
    return [((5-Fraction(b))/2, (5-Fraction(a))/2)
            for (a, b), _ in sp.intervals(sp.prod(factors), eps=sp.Rational(1, 10**12))]


@cache
def spacing(index):
    if index is None:
        return (Fraction(0),)*2
    x = sp.Symbol("x")
    lam = light.LAM[index]
    (a, b), _ = sp.intervals(36*x**2-lam*(36-lam), eps=sp.Rational(1, 10**12))[-1]
    return Fraction(a), Fraction(b)


def nearest(price, allowed):
    """Minimum over both orientations, both incident lines and any output."""
    gaps = []
    # Two or more outgoing quanta exceed the input even on the downhill route.
    two = 2*spacing(0)[0]-spacing(1)[1]-abs(price)
    if two <= 1 or any(lo < 0 for lo, _ in allowed):
        raise ValueError("Recheck the multi-quantum bound")
    for sign, i, j, (lo, hi) in product((1, -1), (0, 1), (None, 0, 1), allowed):
        a = sign*price+lo+spacing(j)[0]-spacing(i)[1]
        b = sign*price+hi+spacing(j)[1]-spacing(i)[0]
        if a <= 0 <= b:
            raise ValueError("Possible passive match")
        gaps.append((min(abs(a), abs(b)), max(abs(a), abs(b)), sign, i, j, (lo+hi)/2))
    lower, upper, sign, i, j, energy = min(gaps, key=lambda row: row[0])
    if upper > two:
        raise ArithmeticError("Unresolved minimum")
    return dict(bound=[str(lower), str(upper)], sign=sign, incident=i, outgoing=j,
                receiver=float(energy), gap=float(lower))


def window(angle, length):
    """Joint success multiplier for the equal superposition of release times."""
    if length <= 0:
        raise ValueError("No release times")
    return float(abs(np.mean(np.exp(1j*angle*np.arange(length))))**2)


def run():
    bands = levels()
    plain = levels(ordinary=True)
    result = {}
    for route, receipt in source().items():
        price = Fraction(receipt["price"])
        mode = route != "AB"
        rates = receipt["light" if mode else "one_zero"]
        spacing_change = light.OMEGA[1]-(light.OMEGA[0] if mode else 0)
        angle_change = light.THETA[1]-(light.THETA[0] if mode else 0)
        row = dict(ordinary=nearest(price, plain), coupled=nearest(price, bands))
        for label, sign in (("down", -1), ("up", 1)):
            work = float(price)+sign*spacing_change
            angle = float(price)/3+sign*angle_change
            p = rates[label]
            row[label] = dict(joint=p, work=work, rms_floor=sqrt(p)*abs(work),
                              clock_floor=2*abs(sin(angle/2))*sqrt(p),
                              coherent=p*window(angle, DEPTH), recorded=p/DEPTH)
        result[route] = row
    return result


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
