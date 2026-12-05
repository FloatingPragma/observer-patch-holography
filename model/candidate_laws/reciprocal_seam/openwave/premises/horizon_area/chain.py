"""The chain for the cosmological constant on the declared Level 202 screen, as the papers state it.

From the RER root:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/horizon_area/chain.py

Inputs are the declared values of the papers: C = 20 * 4^202 cells (premise A1), the calibrated cell area
P* = 1.6309682414 Planck areas (PR-17) and the CODATA central Planck length 1.616255e-35 m.
Three readings of the value: 60-digit decimal arithmetic on the area route Lambda = 12 pi / A, SymPy on the
capacity route Lambda l_P^2 = 3 pi / N with N = C P* / 4 and on the radius route Lambda = 3 / R^2, and the
registered executable model/cosmology.py.

The script also gives the size of the beacon readings that would decide the horizon identification on small
spheres. Those numbers hold only under the assumptions written beside them in the output.
Writes chain.json beside this file.
"""
import json
import math
import os
import re
import sys
from decimal import Decimal, getcontext
from hashlib import sha256
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(RER))

from model.cosmology import postdictions  # noqa: E402

RELEASE = "20261203-electric-seams-v1"
getcontext().prec = 60
PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494")
LEVEL = 202
CELLS = 20 * 4**LEVEL                       # premise A1, declared carrier
P_STAR = Decimal("1.6309682414")            # declared cell area in Planck areas (PR-17)
ELL = Decimal("1.616255e-35")               # CODATA central Planck length used by the papers, metres
ELL_REL_U = Decimal("1.1e-5")               # its relative standard uncertainty (from G)
H_PLANCK = Decimal("6.62607015e-34")        # exact SI
G = Decimal("6.67430e-11")                  # CODATA
C_LIGHT = Decimal(299792458)
MPC = Decimal("3.0856775814913673e22")
OMEGA_M = Decimal("0.3153")                 # supplied measurement (PR-206), used for H0 only
BEACON = RER / "model/candidate_laws/reciprocal_seam/openwave/row_28/beacon_observation/results.json"
INPUTS = ["model/cosmology.py", "model/executable_model/spherical_carrier.py",
          "paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex",
          "model/candidate_laws/reciprocal_seam/openwave/row_28/beacon_observation/results.json"]


def sci(x, digits):
    return f"{x:.{digits}E}"


# ---------------------------------------------------------------- reading 1: area route, decimal
area = Decimal(CELLS) * P_STAR * ELL**2
lam = 12 * PI / area
lam_lp2 = 12 * PI / (Decimal(CELLS) * P_STAR)
radius = (area / (4 * PI)).sqrt()
h_lambda = C_LIGHT * (lam / 3).sqrt()
h_kms = h_lambda * MPC / 1000

# ---------------------------------------------------------------- reading 2: capacity and radius routes, SymPy
N = sp.Integer(CELLS) * sp.Rational("1.6309682414") / 4
lam_lp2_sym = 3 * sp.pi / N
lam_sym = lam_lp2_sym / sp.Rational("1.616255e-35") ** 2
R_sym = sp.sqrt(sp.Integer(CELLS) * sp.Rational("1.6309682414") * sp.Rational("1.616255e-35") ** 2 / (4 * sp.pi))

# ---------------------------------------------------------------- reading 3: the registered executable
registered = postdictions()
vac, dust = registered["conditional_vacuum"], registered["conditional_dust_history"]

# ---------------------------------------------------------------- precision of the digits
ell_computed = (H_PLANCK / (2 * PI) * G / C_LIGHT**3).sqrt()
lam_computed = 12 * PI / (Decimal(CELLS) * P_STAR * ell_computed**2)

# ---------------------------------------------------------------- beacon readings under stated assumptions
# H_L * sqrt(a) / c = sqrt(pi/5) * 2^-L if the whole Level L sphere, with cells of area a, is its observers'
# horizon (row_28/LevelScaling.lean, normalized_rate_sq). A prompt signal crossing one link per tick gives
# H * tick = sqrt(pi/5) * 2^-L * (link / sqrt(a)). A beacon with a two-tick prompt round trip T has lapse
# sech(H T / 2) and the waist ratio W(2T)/W(T) = 4 / (1 + tanh^2(H T / 2))^2.
side = math.sqrt(4 / math.sqrt(3))          # side of an equilateral triangle of unit area
conventions = {"one link of sqrt(a) per tick (vacuum paper, Level 202 unit convention)": 1.0,
               "link = centroid spacing of flat triangular cells of area a": side / math.sqrt(3),
               "link = side of flat triangular cells of area a": side}
LEVELS = (1, 2, 3, 8)
lapse = {}
for name, link in conventions.items():
    xs = [math.sqrt(math.pi / 5) * 2.0**-level * link for level in LEVELS]
    lapse[name] = {"link_over_sqrt_a": float(f"{link:.5g}"), "levels": list(LEVELS),
                   "H_times_tick": [float(f"{x:.6g}") for x in xs],
                   "horizon_radius_in_links": [float(f"{1 / x:.4g}") for x in xs],
                   "lapse_two_tick_round_trip": [float(f"{1 / math.cosh(x):.6g}") for x in xs],
                   "lapse_deficit": [float(f"{1 - 1 / math.cosh(x):.3g}") for x in xs],
                   "waist_ratio_two_tick": [float(f"{4 / (1 + math.tanh(x) ** 2) ** 2:.5g}") for x in xs]}
small = [q for c in lapse.values() for level, q in zip(LEVELS, c["lapse_two_tick_round_trip"]) if level <= 3]
# The row's plan (row_28/LEVEL_SCALING.md): Levels 8, 10, 13 at matched H T = 0.9.
plan_x = 0.9 / 2
plan = {"levels": [8, 10, 13], "duration_ratio": "1:4:32", "matched_H_T": 0.9,
        "W2T_over_WT": float(f"{4 / (1 + math.tanh(plan_x) ** 2) ** 2:.6g}"),
        "W4T_over_WT": float(f"{math.tanh(4 * plan_x) ** 2 / math.tanh(plan_x) ** 2:.6g}"),
        "flat_description": [4, 16]}
beacon = json.loads(BEACON.read_text())["direct_seams"][0]["central_hand_one_pulse_per_productive_commit"]
lo, hi = beacon["simultaneous_99_percent_bounds"]

out = {
    "release": RELEASE, "seed": "none: declared inputs only, no sampling",
    "inputs": {"sha256": {p: sha256((RER / p).read_bytes()).hexdigest() for p in INPUTS},
               "level": LEVEL, "cells": str(CELLS), "cells_float": sci(Decimal(CELLS), 6),
               "cells_equal_5_times_2_pow_406": CELLS == 5 * 2**406, "decimal_digits": getcontext().prec,
               "P_star": str(P_STAR), "planck_length_m": str(ELL), "planck_length_relative_uncertainty": sci(ELL_REL_U, 1),
               "G_for_the_precision_check": str(G), "matter_fraction": str(OMEGA_M)},
    "area_route_decimal": {"C_times_P_star": sci(Decimal(CELLS) * P_STAR, 7), "area_m2": sci(area, 8),
                           "radius_m": sci(radius, 8), "Lambda_lP2": sci(lam_lp2, 10), "Lambda_m-2": sci(lam, 10),
                           "H_Lambda_per_s": sci(h_lambda, 8), "H_Lambda_km_s_Mpc": f"{h_kms:.8f}",
                           "vacuum_acceleration_s-2": sci(h_lambda**2, 8)},
    "capacity_and_radius_routes_sympy": {"N_nats": str(sp.N(N, 10)), "Lambda_lP2": str(sp.N(lam_lp2_sym, 11)),
                                         "Lambda_m-2": str(sp.N(lam_sym, 11)),
                                         "Lambda_m-2_from_radius": str(sp.N(3 / R_sym**2, 11))},
    "registered_executable": {"Lambda_m-2": sci(vac["Lambda_m_minus_2"], 10), "Lambda_lP2": sci(vac["Lambda_lP2"], 10),
                              "H_Lambda_km_s_Mpc": f"{vac['H_Lambda_km_s_Mpc']:.8f}",
                              "entropy_bits": sci(vac["entropy_bits"], 6),
                              "H0_km_s_Mpc_with_matter_fraction": f"{dust['H0_km_s_Mpc']:.6f}",
                              "arithmetic_digits_are_measurement_precision":
                                  registered["calibration"]["arithmetic_digits_are_measurement_precision"]},
    "three_readings_agree_to_eleven_digits": sci(lam, 10) == sci(vac["Lambda_m_minus_2"], 10)
                                             == sci(Decimal(str(sp.N(lam_sym, 11))), 10),
    "precision": {"relative_uncertainty_from_planck_length": sci(2 * ELL_REL_U, 2),
                  "absolute_m-2": sci(2 * ELL_REL_U * lam, 2),
                  "planck_length_from_hbar_G_c_m": sci(ell_computed, 11),
                  "Lambda_with_that_length_m-2": sci(lam_computed, 10),
                  "relative_change": sci(lam_computed / lam - 1, 2)},
    "fixed_screen_equation_of_state": {"w": -1, "cpl_w0_wa": [-1, 0],
                                       "lean": "CapacityLaw.w_eq_neg_one_of_constN, CapacityLaw.cpl_forced_of_constN"},
    "quarter_area": {"per_cell_nats": f"{P_STAR / 4:.11f}", "per_cell_bits": f"{P_STAR / 4 / Decimal(2).ln():.10f}",
                     "level_202_bits": sci(Decimal(CELLS) * P_STAR / 4 / Decimal(2).ln(), 6),
                     "whole_sphere_nats_level_1_and_2": [f"{80 * P_STAR / 4:.2f}", f"{320 * P_STAR / 4:.2f}"]},
    "row_28_journal_bounds_recomputed_nats_per_cell": {
        "external_writes_lower_ln20_over_5": f"{Decimal(20).ln() / 5:.4f}",
        "strict_births_upper_ln2_over_2": f"{Decimal(2).ln() / 2:.4f}"},
    "comparisons_in_the_papers": {
        "Planck_2018_Lambda_m-2": sci(3 * Decimal("0.6847") * (Decimal("67.36") * 1000 / MPC) ** 2 / C_LIGHT**2, 4),
        "percent_below_Planck": f"{(1 - lam / (3 * Decimal('0.6847') * (Decimal('67.36') * 1000 / MPC) ** 2 / C_LIGHT**2)) * 100:.2f}",
        "DESI_DR2_BAO_CMB_posterior_Lambda_lP2_1e-122": ["2.96770360226", "0.0397765841842"],
        "offset_in_posterior_sd": f"{(lam_lp2 * Decimal(10)**122 - Decimal('2.96770360226')) / Decimal('0.0397765841842'):.2f}"},
    "beacon_readings_under_stated_assumptions": {
        "assumptions": ["the whole Level L sphere is the de Sitter horizon of its observers",
                        "each cell has the Level 202 calibrated area a = P* l_P^2",
                        "a prompt signal crosses one link per tick of a qualified proper clock",
                        "the beacon's prompt round trip lasts two ticks"],
        "conventions": lapse, "lapse_range_levels_1_to_3": [min(small), max(small)],
        "row_plan_LEVEL_SCALING": plan,
        "level_202_H_times_tick_vacuum_paper": sci(Decimal(math.sqrt(math.pi / 5)) * Decimal(2) ** -202, 4),
        "resolution_on_record": {"source": "row_28/beacon_observation/results.json", "replicas": "Level 202",
                                 "phase_ratio_99_percent_bounds": [lo, hi],
                                 "half_width_percent": float(f"{(hi - lo) / 2 * 100:.3g}"),
                                 "condition": "conditional on the detector model; covers sampling only"}},
}


def compact(obj):
    """Indented JSON with every list of numbers or short strings on one line."""
    text = json.dumps(obj, indent=1)
    return re.sub(r"\[\s+([-\w.,\s\"/:]+?)\s+\]", lambda m: "[" + re.sub(r",\s+", ", ", m.group(1)) + "]", text) + "\n"


text = compact(out)
(HERE / "chain.json").write_text(text)
print(text, end="")
