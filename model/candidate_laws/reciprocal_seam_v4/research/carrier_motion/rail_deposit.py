"""Enclose the BK/DL deposit and convert its energy on an explicit SI calibration."""

import json
from decimal import Decimal as D
from decimal import localcontext
from fractions import Fraction as F
from itertools import product

from .rail_stress import CONTROL, fr
from .registration import HERE, digest

# SI exact h and c. CODATA 2022 central G and one standard uncertainty.
H = D("6.62607015e-34")
C = D(299792458)
G = D("6.67430e-11")
UG = D("0.00015e-11")
PI = D(
    "3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117067982148086513282306647"
)
CELLS = 20 * 4**202
PATCH = D("1.6309682414")


def scale(g=G):
    planck_length = (H * g / (2 * PI * C**3)).sqrt()
    planck_mass = C**2 * planck_length / g
    radius = planck_length * (CELLS * PATCH / (4 * PI)).sqrt()
    return planck_length, planck_mass, radius


def cosmological_loss(mass, radius, g=G):
    """Empty de Sitter to spherical static mass. The largest positive root."""
    if radius <= 0 or g <= 0 or mass < 0:
        raise ValueError("Requires a positive length, positive G and nonnegative mass")
    u = 2 * g * mass / (C**2 * radius)
    if u == 0:
        return D(0), D(0)
    if 27 * u**2 >= 4:
        raise ValueError("Outside the open cosmological branch")
    # x = fractional area loss, x sqrt(1-x) = u. Never subtract two huge areas.
    low, high = u, min(2 * u, D(2) / 3)
    for _ in range(160):
        mid = (low + high) / 2
        if mid**2 * (1 - mid) < u**2:
            low = mid
        else:
            high = mid
    x = (low + high) / 2
    return x, 4 * PI * radius**2 * x


def calibrated(w, g=G, ticks=1):
    """w generator units per specified interval, ticks = Planck times per interval."""
    if ticks <= 0:
        raise ValueError("Positive proper duration required")
    with localcontext() as ctx:
        ctx.prec = 105
        lp, mp, L = scale(g)
        m = mp * D(w.numerator) / D(w.denominator) / D(ticks)
        fraction, deficit = cosmological_loss(m, L, g)
        radius = L * (1 - fraction).sqrt()
        recovered = C**2 * radius * fraction / (2 * g)
        assert abs(recovered - m) <= abs(m) * D("1e-44")
        return {
            k: float(x)
            for k, x in {
                "planck_length_m": lp,
                "planck_mass_kg": mp,
                "planck_time_s": lp / C,
                "field_equivalent_kg": m,
                "field_joule": m * C**2,
                "if_active_GM_m3_s2": g * m,
                "if_active_GM_over_c2_m": g * m / C**2,
                "if_active_delta_accel_at_1m_m_s2": g * m,
                "empty_horizon_m": L,
                "target_horizon_loss_m2": deficit,
                "target_fraction": fraction,
                "target_radius_loss_m": L * fraction / (1 + radius / L),
                "inverse_control_kg": recovered,
            }.items()
        }


def cut(g, region):
    return sorted(
        d for i in region for d in g.boundary[i] if g.index[d[::-1]] not in region
    )


def one(t, s):
    p, (e, z) = fr.launch(t, [(a, b, n * (s - t)) for a, b, n in CONTROL])
    g = p.chart

    def outer(reg):
        return reg | {g.face(b, a) for i in reg for a, b in g.boundary[i]}

    core = {p.left, p.hidden, p.right}
    box = outer(core)
    guard = outer(box)
    outer(guard)
    rim = cut(g, box)
    h = p.faces["homes"]
    stock = {h[k]: v for k, v in zip(fr.pw.ORDER, fr.TYPES, strict=True)}
    init = stock.copy()
    on = off = e, z + [F()] * (len(g.area) - len(z))

    def difference(field, blank, reg):
        return fr.pw.CHI * sum(
            fr.balance.density(g, i, field) - fr.balance.density(g, i, blank)
            for i in reg
        )

    def compare(field, blank):
        return [field[0][d] - blank[0][d] for d in rim]

    log = []
    for step in range(2):
        on = fr.balance.step(g, on)
        off = fr.balance.step(g, off)
        if step == 0:
            taps = [on[0][d] for d in fr.SIX]
            work = fr.six_readings(p, on[0])
        for link in p.pairs:
            fr.release(p, link, on[0], stock)
        fr.check_charges(on[0], stock)
        assert stock == init if step else stock != init
        log.append(difference(on, off, box))
        assert not any(compare(on, off))
    inner = difference(on, off, core)
    # Verify each changed magnetic face and both sides of each changed electric edge.
    assert {i for i in range(len(g.area)) if on[1][i] != off[1][i]} == core
    edges = {d for d in on[0] if on[0][d] != off[0][d]}
    assert len(edges) == 32 and {g.index[d] for d in edges} == box
    assert log == [work, work] and work == F(t, 27)
    third = compare(fr.balance.step(g, on), fr.balance.step(g, off))
    assert min(map(abs, third)) == F(2, 81)
    return {
        "t": t,
        "detuning_s": s,
        "launch_BC": str(e[h["B"], h["C"]]),
        "six": list(map(str, taps)),
        "work": str(work),
        "enclosed_after_each_release": list(map(str, log)),
        "core_only": str(inner),
        "one_ring_only": str(work - inner),
        "changed_electric_links": len(edges) // 2,
        "rim_change_on_return": list(map(str, compare(on, off))),
    }, {
        "central_faces": [g.boundary[i][0] for i in sorted(core)],
        "enclosing_faces": [g.boundary[i][0] for i in sorted(box)],
        "boundary_links": rim,
        "active_minus_parked_one_write_later": list(map(str, third)),
    }


def make():
    raw = json.loads((HERE / "rail_stress.json").read_bytes())
    assert digest(fr.OUT) == raw["inputs"]["free_return.json"]
    trials = []
    common = None
    for t, s in product((-1, 0, 1), repeat=2):
        row, outer = one(t, s)
        if common is None:
            common = outer
        assert outer == common
        trials.append(row)
    return {
        "source": raw["source"],
        "inputs": {p.name: digest(p) for p in [fr.OUT, HERE / "rail_stress.json"]},
        "scope": "2a vs parked at two matched returns. Finite fields on the enlarged screen cut. 2b conditional SI and spherical vacuum prediction. No active mass, proper area or species read from this conversion.",
        "boundary": common,
        "trials": trials,
        "assumptions": {
            "G": str(G),
            "G_uncertainty": str(UG),
            "h": str(H),
            "c": str(C),
            "seconds_per_write": "one Planck time",
            "action_per_unit": "one hbar",
            "cells": CELLS,
            "empty_area_per_cell_in_planck_areas": str(PATCH),
            "target": "The whole increment contributes to spherical mass with no compensating source inside the horizon, fixed cosmological constant.",
        },
        "positive": {
            k: calibrated(F(1, 27), v)
            for k, v in [("central", G), ("lower_G", G - UG), ("upper_G", G + UG)]
        },
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2, allow_nan=False))
