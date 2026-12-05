"""Row 30: how the valley-referenced frequency depends on the transverse winding.

From the RER root (needs the packages of requirements.txt, SciPy included):
    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/row30_winding.py

Uses the record's exact spectral map F = P/Q of row_30/cell_spectrum.py (lowest conical pair of the
periodic twelve-port array). On an N-period array with 3 | N the mode family is v = 2pi/3 + a eta,
u = pi + v/2 + a k, a = 2pi/N, with eta and k + eta/2 integers. Energies are numerical roots (brentq,
tolerance 1e-15) of F = -+rho. For each winding eta the script fits omega^2 = c^2 k^2 + omega0^2 on the two
smallest allowed k and predicts three more; it lists the rest-frequency ratios against eta = 2, the four held
settings of CELL_READINGS.md, the record's cone bound on every allowed mode with |k|, |eta| <= 4 at N = 384,
and a group-velocity estimate of the strip packet's displacement for eta = 0, 2, 4, 6 next to the record's
packet readings. Writes row30-winding.json beside this script.
"""
from fractions import Fraction
from hashlib import sha256
import json
from math import pi, sqrt
import os
from pathlib import Path
import sys

import numpy as np
import sympy as sp
from scipy.optimize import brentq

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))
from model.candidate_laws.reciprocal_seam.openwave.row_30 import cell_spectrum as cs  # noqa: E402

HERE = Path(__file__).resolve().parent
ROW30 = ROOT / "model/candidate_laws/reciprocal_seam/openwave/row_30"
RELEASE, SOURCE_RUN, SOURCE_SEED = "20261203-electric-seams-v1", "level202-r7904", 2026120202
TAU = 2 * pi


def valley():
    p, q, flat = cs.polynomials()
    (lo, hi), _ = p.intervals(eps=sp.Rational(1, 10**15))[0]
    ystar = (lo + hi) / 2
    f = p.as_expr() / q.as_expr()
    slope = 1 / (2 * abs(float(sp.diff(f, cs.Y).subs(cs.Y, ystar))))
    return float((85 + ystar) / 2), slope, p, q, flat


def energies(N, k, eta):
    a = TAU / N
    v = TAU / 3 + a * eta
    u = pi + v / 2 + a * k
    rho = abs(1 + np.exp(-1j * u) + np.exp(-1j * v))
    lo, hi = float(85 + cs.LOW), float(85 + cs.HIGH)
    if rho < 1e-15:
        return rho, (None, None)
    pair = [brentq(lambda x: cs.spectral_map(x) - sgn * rho, lo, hi, xtol=1e-15) / 2 for sgn in (-1, 1)]
    return rho, pair


def cone_bound(N, e_star, s):
    """The record's bound |(|E-E*|)/a - s r| <= a (B/352 + C (r + a B)^2) on every allowed mode, |k|, |eta| <= 4.

    Checked for each signed energy and read for the frequency omega = (E+ - E-)/2 of the fits.
    """
    a, C = TAU / N, float(cs.INVERSE_REMAINDER)
    worst_ratio = worst_departure = 0.0
    modes, signed_inside = 0, True
    for eta in range(-4, 5):
        for twok in range(-8, 9):
            k = Fraction(twok, 2)
            if (k + Fraction(eta, 2)).denominator != 1 or (twok == 0 and eta == 0):
                continue
            modes += 1
            _, (em, ep) = energies(N, float(k), eta)
            r = sqrt(float(k) ** 2 + 0.75 * eta ** 2)
            B = float(k) ** 2 / 2 + eta ** 2 / 4
            ceiling = a * (B / 352 + C * (r + a * B) ** 2)
            signed_inside &= all(abs(abs(e - e_star) / a - s * r) <= ceiling for e in (em, ep))
            omega = (ep - em) / 2
            worst_ratio = max(worst_ratio, abs(omega / a - s * r) / ceiling)
            worst_departure = max(worst_departure, abs(omega - s * a * r) / omega)
    return {"N": N, "max_abs_k_and_eta": 4, "modes": modes, "every_signed_energy_inside_bound": bool(signed_inside),
            "largest_omega_departure_over_bound": worst_ratio,
            "largest_relative_departure_of_omega_from_s_a_r": worst_departure}


def main():
    e_star, s, p, q, flat = valley()
    readings = (ROW30 / "cell-readings.json").read_bytes()
    out = {"schema": "reciprocal-seam.choice-ledgers.row30-winding.v1", "release": RELEASE,
           "source_run": SOURCE_RUN, "seed": SOURCE_SEED, "source_manifest_sha256": cs.MANIFEST_SHA,
           "input_sha256": {"row_30/cell_spectrum.py": sha256((ROW30 / "cell_spectrum.py").read_bytes()).hexdigest(),
                            "row_30/cell-readings.json": sha256(readings).hexdigest()},
           "source_owner": cs.port_board().offsets[0], "mouths": cs.twice_onsite()[1],
           "winding_settings_j_0_2_minus_2_introduced": {"commits": ["0abd2aae7", "bbaba18d9"], "date": "2026-12-04"},
           "valley_energy": e_star, "cone_coefficient_s": s,
           "P_descending": [int(c) for c in p.all_coeffs()], "Q_descending": [int(c) for c in q.all_coeffs()],
           "flat_band_count": flat.degree(), "inverse_remainder_C": str(cs.INVERSE_REMAINDER)}
    table = []
    N = 384
    a = TAU / N
    for eta in (0, 1, 2, 3, 4, 6, -2):
        ks = [Fraction(2 * j + (eta % 2), 2) for j in range(0, 5)]       # k = 0..4 (even eta), 1/2..9/2 (odd)
        rows = []
        for k in ks:
            rho, (em, ep) = energies(N, float(k), eta)
            omega = 0.0 if em is None else (ep - em) / 2
            lead = s * a * sqrt(float(k) ** 2 + 0.75 * eta ** 2)
            rows.append({"k": str(k), "rho": rho, "omega_exact": omega, "omega_leading": lead,
                         "omega_plus_minus_minus_Estar": [None if em is None else ep - e_star,
                                                          None if em is None else em - e_star]})
        (k0, w0), (k1, w1) = [(float(Fraction(r["k"])), r["omega_exact"]) for r in rows[:2]]
        c2 = (w1 ** 2 - w0 ** 2) / (k1 ** 2 - k0 ** 2)
        m2 = w0 ** 2 - c2 * k0 ** 2
        held = []
        for r in rows[2:]:
            kk = float(Fraction(r["k"]))
            pred = sqrt(max(c2 * kk * kk + m2, 0))
            held.append({"k": r["k"], "predicted": pred, "exact": r["omega_exact"],
                         "relative_miss": abs(pred - r["omega_exact"]) / r["omega_exact"]})
        table.append({"eta": eta, "rows": rows, "fit_c_per_index": sqrt(c2), "fit_c_over_s_a": sqrt(c2) / (s * a),
                      "fit_omega0": sqrt(max(m2, 0)), "fit_omega0_over_s_a_sqrt3_half": sqrt(max(m2, 0)) / (s * a * sqrt(3) / 2),
                      "held_out": held})
    out["N384_by_winding"] = table
    ratios = []
    for n in (48, 96, 192, 384, 768, 1536):
        _, (em, ep) = energies(n, 0.0, 2)
        base = (ep - em) / 2
        row = {"N": n, "omega0_eta2_per_exposure": base}
        for eta in (4, 6):
            _, (em2, ep2) = energies(n, 0.0, eta)
            row[f"omega0_eta{eta}_over_eta2"] = (ep2 - em2) / 2 / base
        ratios.append(row)
    out["rest_frequency_ratios"] = ratios
    held_settings = []
    for h, j in ((1, 0), (1, 2), (4, 2), (1, -2)):
        row = {"h_j": [h, j]}
        for jj in (j, 0, 2, 4):
            k = h - jj / 2
            _, (em, ep) = energies(N, k, jj)
            row[f"omega_1e9_at_j={jj}"] = round(((ep - em) / 2) * 1e9, 1) if em is not None else 0.0
        held_settings.append(row)
    out["held_settings_vs_winding"] = held_settings
    out["record_cone_bound"] = cone_bound(N, e_star, s)
    # Strip packet of CELL_READINGS.md: longitudinal envelope centred 10 indices from the valley, two-bin
    # momentum spread, exposure 1024 pi. Displacement = exposure x dE/du averaged over |envelope|^2.
    T = 1024 * pi
    m = np.arange(-40, 41)
    weights = np.exp(-(m - 10.0) ** 2 / 8)
    weights /= weights.sum()
    packet = []
    for eta in (0, 2, 4, 6):
        disp = 0.0
        for mm, w in zip(m, weights):
            kk = mm - eta / 2
            dk = 1e-3
            _, (lo1, hi1) = energies(N, kk + dk, eta)
            _, (lo0, hi0) = energies(N, kk - dk, eta)
            if lo1 is None or lo0 is None:
                continue
            disp += w * T * (hi1 - hi0) / (2 * dk) / a
        packet.append({"eta": eta, "mean_displacement_columns_upper_branch": disp})
    strip = json.loads(readings)["strip_packet"]
    upper = next(t for t in strip["terminal"] if t["setting"] == "released_upper")
    out["packet_displacement_vs_winding"] = {
        "group_velocity_estimate": packet,
        "record_transverse_index": strip["transverse_index"],
        "record_upper_observed_mean_column": upper["observed_mean_column"],
        "record_upper_expected_mean_column": upper["expected_mean_column"]}
    (HERE / "row30-winding.json").write_text(json.dumps(out, indent=1) + "\n")

    print(f"E* = {e_star:.10f}, s = {s:.10f}, flat bands {flat.degree()}, C = {cs.INVERSE_REMAINDER}")
    for t in table:
        r0 = t["rows"][0]
        print(f"eta={t['eta']:>2}: omega(k={r0['k']}) = {r0['omega_exact']:.6e}; fit c/(s a) = {t['fit_c_over_s_a']:.5f}; "
              f"omega0/(s a sqrt3/2) = {t['fit_omega0_over_s_a_sqrt3_half']:.5f}; held-out misses "
              + ", ".join(f"k={h['k']}: {h['relative_miss']:.2e}" for h in t["held_out"]))
    for r in ratios:
        print("N", r["N"], "ratios eta4/eta2 =", f"{r['omega0_eta4_over_eta2']:.4f}", "eta6/eta2 =", f"{r['omega0_eta6_over_eta2']:.4f}")
    for r in held_settings:
        print(r)
    b = out["record_cone_bound"]
    print(f"cone bound at N = {b['N']}: {b['modes']} modes, every signed energy inside: {b['every_signed_energy_inside_bound']}; "
          f"omega: largest departure / bound {b['largest_omega_departure_over_bound']:.2f}, "
          f"largest departure from s a r {b['largest_relative_departure_of_omega_from_s_a_r']:.2%} of omega")
    for r in packet:
        print(f"packet eta = {r['eta']}: {r['mean_displacement_columns_upper_branch']:.3f} columns")
    print("record packet: transverse index", strip["transverse_index"], "observed", upper["observed_mean_column"],
          "expected", upper["expected_mean_column"])


if __name__ == "__main__":
    main()
