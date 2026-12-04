"""Passive neutral bands on the screen with all twelve physical ports per owner."""

import argparse
from functools import lru_cache
import json
from math import ceil, hypot, pi, sqrt
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.optimize import brentq

from model.experiments.joined_seam.replay import KAPPA, LOADS, VACANT, WEAK_UP
from ...electric import CHARGE_THIRDS, swap_term
from ..receipts import matches
from .port_transfer import MANIFEST_SHA, port_board


OUT = Path(__file__).with_name("cell-spectrum.json")
Y = sp.Symbol("y")  # y = twice the material energy minus 85
LOW, HIGH = sp.Rational(-381, 100), sp.Rational(-377, 100)
# Taylor remainder for the energy E=(85+F^{-1}(z))/2 on the lowest pair.
INVERSE_REMAINDER = sp.Rational(51, 4*176**3)


def twice_onsite():
    board = port_board()
    mouths = sorted(a for i, a, _, _ in board.physical_gateways if i == 0)
    if mouths != [0, 2, 8]:
        raise ValueError("The radius-two source cell has different physical mouths")
    adjacency = sp.zeros(12)
    for a, b in board.internal_edges:
        adjacency[a, b] = adjacency[b, a] = 1
    degree = [sum(adjacency.row(i)) + int(i in mouths) for i in range(12)]
    swap = swap_term(WEAK_UP, VACANT)
    contrast = KAPPA * (LOADS[WEAK_UP] - LOADS[VACANT])**2
    if (swap.left, swap.right, swap.amplitude, swap.flux, CHARGE_THIRDS[WEAK_UP]) != (VACANT, WEAK_UP, 1, 0, 0):
        raise ValueError("The neutral material column changes the field or the stock calibration")
    return sp.diag(*[(2*contrast + 1)*d for d in degree]) - adjacency, mouths


@lru_cache(maxsize=1)
def polynomials():
    """Derive P, Q and the flat factor in y from the nine interior port equations."""
    h, mouths = twice_onsite()
    interior = sorted(set(range(12)) - set(mouths))
    pencil = h - (85 + Y) * sp.eye(12)
    inside = pencil.extract(interior, interior)
    coupling = pencil.extract(mouths, interior)
    boundary = (pencil.extract(mouths, mouths) - coupling * inside.inv(method="DM") * coupling.T).applyfunc(sp.factor)
    b = boundary[0, 1]
    a = sp.factor(boundary[0, 0] - b)
    if (boundary - a*sp.eye(3) - b*sp.ones(3)).applyfunc(sp.cancel) != sp.zeros(3):
        raise ValueError("The three physical gateway responses lack permutation symmetry")
    d = a*a - 1
    numerator, denominator = sp.fraction(sp.factor((d + 3*a*b) / b))
    flat = sp.factor(inside.det(method="domain-ge")**2 * d * b**2 / denominator**2)
    p, q, flat = (sp.Poly(expr, Y) for expr in (numerator, denominator, flat))
    if (p.degree(), flat.degree(), p.LC(), flat.LC()) != (7, 10, 1, 1):
        raise ValueError("Incomplete physical-port characteristic polynomial")
    if any(p.gcd(other).degree() for other in (q, flat, p.diff())):
        raise ValueError("A valley root is flat, singular or repeated")
    return p, q, flat


def spectral_map(x):
    """Signed spectral coordinate F at twice-energy x (vectorized numerical evaluation)."""
    p, q, _ = polynomials()
    y = np.asarray(x) - 85
    return np.polyval([float(c) for c in p.all_coeffs()], y) / np.polyval([float(c) for c in q.all_coeffs()], y)


def positive_on_low_interval(expr):
    """Use real-root counts and one sign to certify a strict rational inequality."""
    num, den = (sp.Poly(v, Y) for v in sp.fraction(sp.cancel(expr)))
    if num.count_roots(LOW, HIGH) or den.count_roots(LOW, HIGH) or num.eval(LOW)*den.eval(LOW) <= 0:
        raise ValueError("The proposed uniform interval bound has a zero, pole or wrong sign")


def report():
    p, q, flat = polynomials()
    f = p.as_expr() / q.as_expr()
    first, second = sp.diff(f, Y), sp.diff(f, Y, 2)
    # These rational tests cover all |1+e^iu+e^iv| <= 3, not just the sampled frequencies.
    if not f.subs(Y, LOW) < -3 < 3 < f.subs(Y, HIGH):
        raise ValueError("The interval cannot contain the complete lowest pair")
    for expr in (first-176, 180-first, 51-second, 51+second):
        positive_on_low_interval(expr)
    roots = p.intervals(eps=sp.Rational(1, 10**13))
    if len(roots) != 7 or p.count_roots(-sp.oo, LOW) or flat.count_roots(-sp.oo, HIGH):
        raise ValueError("A cone is missing or the lowest valley contains another line")
    cones = []
    for (lo, hi), multiplicity in roots:
        if multiplicity != 1:
            raise ValueError("A conical slope is undefined")
        # The root interval certifies the energy. The displayed derivative is approximate.
        center = (hi + lo) / 2
        s = 1 / (2 * abs(first.subs(Y, center)))
        cones.append({"energy_bounds_1e10": [int(sp.floor((85+lo)*10**10/2)), int(sp.ceiling((85+hi)*10**10/2))],
                      "cone_coefficient_approx": round(float(s), 10)})
    e0 = (85 + float(sum(roots[0][0])/2)) / 2
    speed = cones[0]["cone_coefficient_approx"]
    panels = []
    for period in (48, 96, 192, 384):
        spacing = 2*pi / period
        for eta in (-2, 0, 2):
            for k in (0, 1, 3):
                v = 2*pi/3 + spacing*eta
                u = pi + v/2 + spacing*k
                rho = abs(1 + np.exp(-1j*u) + np.exp(-1j*v))
                line_pair = [brentq(lambda x: spectral_map(x) - sign*rho, float(85+LOW), float(85+HIGH),
                                     xtol=2e-14) / 2 for sign in (-1, 1)]
                predicted = [(e-e0)/spacing for e in line_pair]
                r = hypot(k, sqrt(3)*eta/2)
                remainder = eta**2/4 + k**2/2
                # The slope bound s < 1/352 and the inverse error bound are both exact.
                error = spacing * (remainder/352 + float(INVERSE_REMAINDER)*(r+spacing*remainder)**2)
                if max(abs(abs(w) - speed*r) for w in predicted) > error + 2e-9:
                    raise ValueError("Neutral material energy lies outside the proved cone bound")
                panels.append({"period": period, "transverse_offset": eta, "longitudinal_offset": k,
                               "scaled_relative_frequencies": [round(w, 9) for w in predicted],
                               "limiting_magnitude": round(speed*r, 9),
                               "absolute_error_ceiling": ceil(error*1e9)/1e9})
    return {"manifest_sha256": MANIFEST_SHA, "source_owner": port_board().offsets[0],
            "variable": "twice_energy_minus_85", "P_descending": list(map(int, p.all_coeffs())),
            "Q_descending": list(map(int, q.all_coeffs())), "flat_descending": list(map(int, flat.all_coeffs())),
            "valley_doublets": cones, "flat_bands_including_multiplicity": flat.degree(),
            "lowest_twice_energy_interval": ["81.19", "81.23"],
            "uniform_quadratic_inverse_remainder": str(INVERSE_REMAINDER), "refinement": panels}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        if not matches(OUT, result):
            raise SystemExit("Different full-port neutral spectrum")
        print("Verified seven physical-port cones, ten flat bands and the finite massive limit.")
    else:
        print(json.dumps(result, indent=2))
