"""Bound a horizon-priced source using independent records and the measured sparsity."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isclose, log, pi, sqrt
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
COSMOLOGY = HERE.parents[5] / "code/cosmology"
SCREEN = COSMOLOGY / "level202_screen/discrete_spherical_refinement.py"
LENSES = COSMOLOGY / "rar_deep_regime/receipts/lensing_profile.json"
LENS_PIN = "a4e6bc74ec6fd736151a35180f20cd626615b4130a1b1d4de53ff52b52766bbd"
FOUR_G = 4 * 4.52e-30 * 3.086e16  # Brouwer et al. acceleration per M_sun / pc^2
C = 299792458
HBAR = 6.62607015e-34 / (2 * pi)


def thermal_limits(records, screen):
    # The first law fixes the energy per nat of horizon entropy. Applying
    # this price to the local record and crediting its signed variation as
    # active mass are hypotheses tested in this comparison.
    radius = float(screen["level202"]["R_dS_m"])
    lp = float(screen["inputs"]["planck_length_m"])
    mass_per_nat = HBAR / (2 * pi * radius * C)
    a_ds = C**2 / radius
    prices = records["level202_both_cuts"]["sector_residual"]
    prob = {Q(k): Q(v, sum(prices.values())) for k, v in prices.items()}
    if prob != {-Q(1, 4): Q(1, 33), 0: Q(31, 33), Q(1, 4): Q(1, 33)}:
        raise ValueError("The signed score law differs")
    var = sum(x**2 * p for x, p in prob.items())
    nat = log(2)
    entropy = -sum(float(p) * log(p) for p in prob.values())
    limits = {}
    # h is the charged entropy of one independent score. A separate
    # assumption requires a one-spacing aperture to resolve one fair bit.
    for tag, h in (("whole_bit", nat), ("lossless_score", entropy),
                   ("only_charge_the_sign", float(16 * var) * nat)):
        var_per_kg = mass_per_nat * nat**2 * float(var) / h
        upper = a_ds * nat * float(var) / (2 * h)
        # Independently restore G and the area scale in SI units.
        G = lp**2 * C**3 / HBAR
        d_min = lp * sqrt(nat / pi)
        if not isclose(upper, G * var_per_kg / d_min**2, rel_tol=2e-14):
            raise ArithmeticError("Area and thermal conversion disagree")
        limits[tag] = dict(charged_nats=h, variance_per_mass_kg=var_per_kg,
                           upper_acceleration_m_s2=upper)
    if not isclose(limits["only_charge_the_sign"]["upper_acceleration_m_s2"], a_ds / 32):
        raise ArithmeticError("The relaxed signed bound is not saturated")
    return dict(radius_m=radius, one_nat_kg=mass_per_nat, one_bit_kg=mass_per_nat * nat,
                horizon_acceleration_m_s2=a_ds, variance_bits_squared=str(var),
                score_entropy_nats=entropy, minimum_spacing_in_planck_lengths=sqrt(nat / pi),
                cases=limits)


def compare(profile, limits):
    # Same six isolation bins and positive weights as the finite-halo check.
    # The compact baryonic and extra components may both sit fully inside
    # each cylinder. Any positive exterior shell lowers differential shear.
    lower = np.asarray(profile["lower_bin_edge_m_s2"])
    keep = lower >= 1e-13
    b = np.asarray(profile["g_bar_m_s2"])[keep]
    if len(b) != 6:
        raise ValueError("Isolation bin selection changed")
    high = (2 * b - lower[keep]) * 10**0.2
    cov = np.asarray(profile["covariance"])[np.ix_(keep, keep)]
    w = 1 / np.diag(cov)
    w /= w.sum()
    signal = float(w @ np.asarray(profile["tangential_esd"])[keep])
    cross = float(w @ np.asarray(profile["cross_esd"])[keep])
    se = sqrt(float(w @ cov @ w))
    core = float(w @ high) * 4 / (pi * FOUR_G)
    scale = float(w @ np.sqrt(high)) * 4 / (pi * FOUR_G)
    # Necessity only. No inferred amplitude is used for a forecast.
    floor = (max(0.0, signal - 2 * se - core) / scale)**2
    rows = {}
    for setting, model in limits["cases"].items():
        a = model["upper_acceleration_m_s2"]
        upper = core + sqrt(a) * scale
        ratio = floor / a
        rows[setting] = dict(maximum_mean_esd=upper, gap_in_statistical_errors=(signal-upper)/se,
                             minimum_variance_multiplier_at_two_errors=ratio,
                             resolution_radius_over_spacing_needed=sqrt(ratio))
    return dict(bins=len(b), observed_mean_esd=signal, propagated_statistical_error=se,
                cross_mean_esd=cross, max_baryon_mean_esd=core, two_error_floor_m_s2=floor,
                upper_baryonic_accelerations=high.tolist(), positive_weights=w.tolist(),
                tests=rows)


def recorded(value):
    # Stable precision for the floating-point covariance sums.
    if isinstance(value, dict):
        return {key: recorded(item) for key, item in value.items()}
    if isinstance(value, list):
        return [recorded(item) for item in value]
    return float(format(value, ".12g")) if isinstance(value, float) else value


def run():
    raw = LENSES.read_bytes()
    if sha256(raw).hexdigest() != LENS_PIN:
        raise ValueError("Different lensing record")
    lens = json.loads(raw)
    screen = run_path(str(SCREEN))["report"]()
    records = (HERE / "receipt.json").read_bytes()
    limits = thermal_limits(json.loads(records), screen)
    surveys = {name: compare(lens["profiles"][name], limits)
               for name in ("KiDS-bright", "GAMA")}
    return dict(screen_sha256=sha256(SCREEN.read_bytes()).hexdigest(),
                source_sha256=sha256(records).hexdigest(), lens_receipt_sha256=LENS_PIN,
                lens_archive_sha256=lens["archive_sha256"], thermal=limits,
                interpretation="first-order thermal budget, binary radial resolution, common weak metric",
                excess_surface_density_units="solar masses per square parsec", surveys=surveys)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    data = json.dumps(recorded(run()), indent=2, allow_nan=False) + "\n"
    if cli.parse_args().verify:
        if data != (HERE / "horizon.json").read_text():
            raise ValueError("Horizon or lens comparison changed")
        print("Verified the thermal scale and both isolated lens comparisons")
    else:
        print(data, end="")
