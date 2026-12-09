"""What the clock- and light-preserving freedom of the fixed-volume calculation predicts for three material readings."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from tools.strict_json import load
from .source_map import dump

HERE = Path(__file__).resolve().parent
FIXED_VOLUME = HERE.parent / "tagged_mass_response" / "fixed-volume.json"
RADIUS = Q(1, 4)                       # the comparison ball of the fixed-volume calculation
ALPHAS = (Q(-1, 16), Q(0), Q(1, 16))   # its three members
TIMES = (Q(1, 4), Q(1, 2), Q(1))       # central clock, in the common chart unit, light speed one
ETA = sp.diag(-1, 1, 1, 1)


def curvature():
    """Einstein and Ricci tensors of g = (1 + alpha r^2)^2 eta at the central event, from the metric itself."""
    t, x, y, z, alpha = sp.symbols("t x y z alpha", real=True)
    coords = (t, x, y, z)
    omega = 1 + alpha * (x**2 + y**2 + z**2)
    g = omega**2 * ETA
    inverse = g.inv()
    gamma = [[[sum(inverse[a, d] * (sp.diff(g[d, b], coords[c]) + sp.diff(g[d, c], coords[b]) - sp.diff(g[b, c], coords[d]))
                   for d in range(4)) / 2 for c in range(4)] for b in range(4)] for a in range(4)]
    origin = {x: 0, y: 0, z: 0}

    def ricci(b, c):
        value = sum(sp.diff(gamma[a][b][c], coords[a]) - sp.diff(gamma[a][b][a], coords[c])
                    + sum(gamma[a][a][d] * gamma[d][b][c] - gamma[a][c][d] * gamma[d][b][a] for d in range(4))
                    for a in range(4))
        return sp.simplify(value.subs(origin))
    ric = sp.Matrix(4, 4, ricci)
    scalar = sp.simplify(sum(ETA[a, a] * ric[a, a] for a in range(4)))          # omega = 1 at the origin
    einstein = sp.simplify(ric - scalar * ETA / 2)
    # The central worldline is a geodesic with proper time t: the first derivatives of omega vanish on it.
    central = [sp.simplify(gamma[a][0][0].subs(origin)) for a in range(4)]
    # Null directions: for eta(k, k) = 0 the connection of g returns a multiple of k, so every null path
    # of eta is a null path of g up to its parametrization.
    k1, k2, k3 = sp.symbols("k1 k2 k3", real=True)
    k = (sp.sqrt(k1**2 + k2**2 + k3**2), k1, k2, k3)
    lam = 2 * sum(k[a] * sp.diff(sp.log(omega), coords[a]) for a in range(4))
    null = [sp.simplify(sum(gamma[a][b][c] * k[b] * k[c] for b in range(4) for c in range(4)) - lam * k[a]) for a in range(4)]
    if central != [0] * 4 or null != [0] * 4:
        raise ArithmeticError("The family moves the central clock or a null direction")
    if (einstein != sp.diag(-12 * alpha, 8 * alpha, 8 * alpha, 8 * alpha) or ric != sp.diag(6 * alpha, *[-10 * alpha] * 3)
            or scalar != -36 * alpha):
        raise ArithmeticError("The central curvature of the family changed")
    # Read through the Einstein relation at the centre: energy density G_tt, pressure G_xx, in units 8 pi G = 1.
    density, pressure = einstein[0, 0], einstein[1, 1]
    fluid = {"pressure_over_energy_density": str(sp.simplify(pressure / density)),
             "active_over_energy_density": str(sp.simplify((density + 3 * pressure) / density)),
             # Under an isotropic strain d ln L the energy E = rho V changes by -3 p V, so its exponent is -3 p / rho.
             "isotropic_strain_exponent": str(sp.simplify(-3 * pressure / density))}
    return {"einstein_uu": str(einstein[0, 0]), "einstein_xx": str(einstein[1, 1]), "ricci_uu": str(ric[0, 0]),
            "ricci_scalar": str(scalar)}, fluid


def null_cone_fixes_conformal_class():
    """A symmetric tensor that vanishes on every null direction of eta is a multiple of eta.

    The ten directions below give nine independent conditions on its ten components, which is all a tensor
    that vanishes on every null direction can meet short of vanishing. Directions in one plane give fewer.
    """
    entries = sp.symbols("h0:10")
    h = sp.zeros(4, 4)
    slots = [(a, b) for a in range(4) for b in range(a, 4)]
    for symbol, (a, b) in zip(entries, slots, strict=True):
        h[a, b] = h[b, a] = symbol
    directions = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1),
                  (Q(3, 5), Q(4, 5), 0), (Q(3, 5), 0, Q(4, 5)), (0, Q(3, 5), Q(4, 5)), (Q(3, 5), Q(-4, 5), 0)]
    equations = [sum(h[a, b] * k[a] * k[b] for a in range(4) for b in range(4)) for k in ((1, *n) for n in directions)]
    conditions = sp.Matrix([[sp.diff(equation, symbol) for symbol in entries] for equation in equations]).rank()
    solution = sp.linsolve(equations, entries)
    (general,) = solution
    free = sorted(set().union(*(sp.sympify(v).free_symbols for v in general)), key=str)
    built = sp.Matrix(4, 4, lambda a, b: general[slots.index((min(a, b), max(a, b)))])
    if conditions != 9 or len(free) != 1 or sp.simplify(built - built[1, 1] * ETA) != sp.zeros(4, 4):
        raise ArithmeticError("The null cone leaves more than the conformal factor free")
    return {"null_directions_used": len(directions), "independent_conditions": conditions, "free_parameters": len(free)}


def matched_volume_area(alpha, radius=RADIUS, digits=12):
    """Area of the sphere that encloses the proper volume of the flat ball, over the flat area, as an interval."""
    def volume(r):                                   # proper volume / 4 pi = integral of s^2 (1 + alpha s^2)^3
        return r**3 / 3 + 3 * alpha * r**5 / 5 + 3 * alpha**2 * r**7 / 7 + alpha**3 * r**9 / 9

    def area(r):                                     # proper area / (4 pi radius^2)
        return r**2 * (1 + alpha * r**2) ** 2 / radius**2
    target, lo, hi = radius**3 / 3, Q(0), 2 * radius
    if not (volume(lo) < target < volume(hi) and 1 + 3 * alpha * hi**2 > 0):
        raise ArithmeticError("The matched radius left the monotone range")
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if volume(mid) <= target else (lo, mid)
    scale = 10**digits
    low, high = sorted((area(lo), area(hi)))
    return [Q(int(low * scale // 1), scale), Q(int(-(-high * scale // 1)), scale)]


def probe_range(alpha, start, time):
    """Radar range of a probe released from rest at chart radius `start`, read on the central clock.

    Null rays keep their chart paths and the central clock reads chart time, so the range is the chart
    radius at reflection. The probe keeps omega^2 dt/dtau, which gives (dr/dt)^2 = 1 - omega(r)^2/omega(start)^2
    and r'' = -omega omega' / omega(start)^2. The closed form is r = start cn(w t | m).
    """
    mp.mp.dps = 40
    a, r0, t = (mp.mpf(v.numerator) / v.denominator for v in (alpha, start, time))
    if alpha == 0:
        return r0
    omega0 = 1 + a * r0**2
    w2, m = 2 * a / omega0, a * r0**2 / (2 * omega0)
    closed = r0 * mp.re(mp.ellipfun("cn", mp.sqrt(mp.mpc(w2)) * t, m))

    def field(_, state):
        r, v = state
        return [v, -(1 + a * r**2) * 2 * a * r / omega0**2]
    r, v = mp.odefun(field, 0, [r0, 0])(t)
    if abs(r - closed) > mp.mpf(10) ** -25 or abs(v**2 - (1 - ((1 + a * r**2) / omega0) ** 2)) > mp.mpf(10) ** -25:
        raise ArithmeticError("The released probe left its first integral")
    return closed


def separation_ratio(alpha, start, angle, time):
    """Chart separation of two bodies released from rest at one radius, an angle apart, over its value at release.

    In chart time a body of the family obeys x'' = -(1 - v^2) grad ln omega. Both bodies are integrated in the
    plane, with no use of the radial law.
    """
    mp.mp.dps = 40
    a, r0, t, theta = (mp.mpf(v.numerator) / v.denominator for v in (alpha, start, time, angle))

    def field(_, state):
        x, y, vx, vy = state
        pull = -(1 - vx**2 - vy**2) * 2 * a / (1 + a * (x**2 + y**2))
        return [vx, vy, pull * x, pull * y]
    ends = [mp.odefun(field, 0, [r0 * mp.cos(phi), r0 * mp.sin(phi), 0, 0])(t) for phi in (0, theta)]
    apart = mp.sqrt((ends[0][0] - ends[1][0]) ** 2 + (ends[0][1] - ends[1][1]) ** 2)
    return apart / (2 * r0 * mp.sin(theta / 2))


def sensitivities():
    """First-order changes per unit alpha at the flat member, derived from the formulas of this module."""
    a, r, radius, t, r0 = sp.symbols("alpha r R t r_0", positive=True)
    volume = r**3 / 3 + 3 * a * r**5 / 5 + 3 * a**2 * r**7 / 7 + a**3 * r**9 / 9
    area = r**2 * (1 + a * r**2) ** 2 / radius**2
    flat = {a: 0, r: radius}
    slope = -sp.diff(volume, a) / sp.diff(volume, r)                    # dr/dalpha at matched volume
    area_rate = sp.simplify((sp.diff(area, a) + sp.diff(area, r) * slope).subs(flat))
    # r'' = -omega omega' / omega(r0)^2. At first order in alpha the body sits at r0, so r = r0 + alpha rho(t).
    pull = sp.diff(-(1 + a * r**2) * 2 * a * r / (1 + a * r0**2) ** 2, a).subs({a: 0, r: r0})
    range_rate = sp.simplify(sp.integrate(sp.integrate(pull, t), t) / r0)
    return area_rate, range_rate


def decimal(value, digits=10):
    """A decimal string of a rational or a high-precision number, rounded to the stated digits."""
    if isinstance(value, Q):
        scaled = round(value * 10**digits)
        return f"{scaled // 10**digits}.{scaled % 10**digits:0{digits}d}"
    return mp.nstr(value, digits + 1, strip_zeros=False) if value >= 1 else mp.nstr(value, digits, strip_zeros=False)


def run():
    stored = load(FIXED_VOLUME)
    members = {}
    for alpha in ALPHAS:
        area = matched_volume_area(alpha)
        theirs = [Q(v) for v in stored["arms"][str(alpha)]["area_over_control"]]
        if not (theirs[0] <= area[1] and area[0] <= theirs[1]) or Q(stored["arms"][str(alpha)]["central_einstein_uu"]) != -12 * alpha:
            raise ArithmeticError("The matched-volume area differs from the fixed-volume receipt")
        acceleration = 2 * alpha * RADIUS / (1 + alpha * RADIUS**2)
        ranges = {str(t): decimal(probe_range(alpha, RADIUS, t) / (mp.mpf(RADIUS.numerator) / RADIUS.denominator)) for t in TIMES}
        if alpha and any((float(v) < 1) != (alpha > 0) for v in ranges.values()):
            raise ArithmeticError("The released probe moved the other way")
        members[str(alpha)] = {
            "central_einstein_uu": str(-12 * alpha),
            "ricci_uu": str(6 * alpha),
            "area_at_matched_volume_over_flat": [decimal(v, 12) for v in area],
            "initial_inward_acceleration_at_radius": str(acceleration),
            "range_over_release_radius_at_central_clock": ranges,
        }
    lo, hi = members[str(ALPHAS[0])], members[str(ALPHAS[2])]
    if not (Q(lo["area_at_matched_volume_over_flat"][1]) < 1 < Q(hi["area_at_matched_volume_over_flat"][0])
            and Q(lo["initial_inward_acceleration_at_radius"]) < 0 < Q(hi["initial_inward_acceleration_at_radius"])):
        raise ArithmeticError("The sign lock between area and release failed")
    # Second-order check of the released range: r/r0 = 1 - alpha t^2 / (1 + alpha r0^2) + O(t^4).
    for alpha in (ALPHAS[0], ALPHAS[2]):
        t = Q(1, 64)
        got = probe_range(alpha, RADIUS, t) / (mp.mpf(RADIUS.numerator) / RADIUS.denominator)
        lead = 1 - mp.mpf(alpha.numerator) / alpha.denominator * (mp.mpf(1) / 64) ** 2 / (1 + mp.mpf(alpha.numerator) / alpha.denominator / 16)
        if abs(got - lead) > mp.mpf(10) ** -9:
            raise ArithmeticError("The leading range change is not the initial acceleration")
    centre, fluid = curvature()
    area_rate, range_rate = sensitivities()
    # Two bodies released a quarter turn apart keep the radial law of one body: their separation follows the range.
    worst = mp.mpf(0)
    for alpha in (ALPHAS[0], ALPHAS[2]):
        for time in TIMES:
            ratio = probe_range(alpha, RADIUS, time) / (mp.mpf(RADIUS.numerator) / RADIUS.denominator)
            worst = max(worst, abs(separation_ratio(alpha, RADIUS, Q(157, 100), time) - ratio))
    if worst > mp.mpf(10) ** -20:
        raise ArithmeticError("The separation of two released bodies leaves the radial law")
    # The first-order rates against the members themselves, at a contrast of one part in 4096.
    small = Q(1, 4096)
    low, high = matched_volume_area(small)
    drift = probe_range(small, RADIUS, Q(1)) / (mp.mpf(RADIUS.numerator) / RADIUS.denominator) - 1
    r_symbol, t_symbol = sp.Symbol("R", positive=True), sp.Symbol("t", positive=True)
    if (abs(float((low + high) / 2 - 1) / float(small) - float(area_rate.subs(r_symbol, RADIUS))) > 1e-4
            or abs(float(drift) / float(small) - float(range_rate.subs(t_symbol, 1))) > 1e-3):
        raise ArithmeticError("A first-order rate misses its member")
    return {
        "family": "g = (1 + alpha r^2 chi)^2 eta, chi = 1 near the central event",
        "curvature_at_centre": centre,
        "null_cone": null_cone_fixes_conformal_class(),
        "einstein_fluid_reading": fluid,
        "comparison_ball_radius": str(RADIUS),
        "members": members,
        "rate_per_unit_alpha_at_the_flat_member": {
            "area_at_matched_volume": str(area_rate),
            "range_to_released_body": str(range_rate),
            "separation_of_two_released_bodies": str(range_rate),
            "range_over_area": str(sp.simplify(range_rate / area_rate)),
        },
        "separation_follows_range_within": "1e-20",
        "agrees_with_fixed_volume_receipt": True,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = run()
    target = HERE / "conformal-family.json"
    if args.write:
        target.write_text(dump(result), encoding="utf-8", newline="\n")
    elif args.verify:
        if not matches(target, result):
            raise SystemExit("The conformal family differs from its receipt")
    else:
        print(json.dumps(result, indent=1))
