"""Transfer the neutral release coefficient to three independent photometric masses."""

import argparse
from hashlib import sha256
import json
from math import log, log1p, pi, sqrt
from pathlib import Path
from runpy import run_path

from ..star_source.chart import manifest, require
from . import calibration, stationary

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[5] / "code/cosmology"
DATA = BASE / "rar_deep_regime/outer_orbit_transfer"
SCREEN = BASE / "level202_screen/discrete_spherical_refinement.py"
C = 299792458
GM_SUN = 1.3271244e20
KPC = 3.0856775814913673e19
AREA = sqrt(3) / 4
H = 1 / 3
KAPPA = 18
PULSE = H * sqrt(1.5)
PHASE = H / (2 * KAPPA)
COULOMB = sqrt(3) / (2 * pi)
RAW = "63ba426f9f11b89db24030fdd823e7c7dae7972543766c6289edf8e5bcad0813"
ENROLLED = "e6be83d64ac8ecd2606acb2c3306f81a384cc1cec25e5a0315d1784ba81d0799"


def occupation(entropy_fraction, bins):
    # One sign on a paid position in a bank of bins per screen owner.
    # Use an ideal packing allowance. The four-site exclusion itself
    # need not realize the entropy of independent bins.
    lo, hi = 0.0, 0.5
    for _ in range(120):
        x = (lo + hi) / 2
        cost = bins * (x * log(2 / x) - (1 - x) * log1p(-x))
        if cost < entropy_fraction:
            lo = x
        else:
            hi = x
    return bins * lo


def galaxies():
    sources = (DATA / "inputs.json").read_bytes()
    decision = (DATA / "results.json").read_bytes()
    require(
        sha256(sources).hexdigest() == RAW and sha256(decision).hexdigest() == ENROLLED,
        "Changed orbit sample",
    )
    cut = json.loads(decision)["enrollment"]
    for g in json.loads(sources)["galaxies"]:
        if all(cut[g["name"]][k] for k in ("deep", "mass80_pass", "radial_pass")):
            yield g


def speed(coeff, v3, rate, rho, octaves, pace=None):
    # v3 is the second moment of the net charge in thirds, per point.
    # The home-orientation projection is already in coeff.
    D = 2 * pi * rho * COULOMB**2 * v3
    tau = PHASE / rate if pace is None else pace
    return coeff * sqrt(pi) / 2 * sqrt(D / octaves) * (tau / PULSE) ** 2


def predict(g, screen, survey):
    mass = 0.8 * g["stellar_unit_msun"] + g["helium_hi_msun"]
    gm = mass * GM_SUN
    size = float(screen["level202"]["R_dS_m"])
    count = int(screen["level202"]["cells_exact"])
    lp = float(screen["inputs"]["planck_length_m"])
    # Horizon entropy loss per site and mass energy per site in Planck units.
    budget = gm / (C * C * lp * count)
    ent = 2 * pi * size / lp * budget
    check = float(screen["inputs"]["pixel"]) / 2 * gm / (C * C * size)
    require(abs(ent / check - 1) < 1e-10, "Horizon mass conversion")
    levels = log(sqrt(count * AREA / pi) / 2)
    point = gm / (KPC * g["radius_kpc"])
    items = {}
    for label, k, v3, vlocal in [
        ("sign_only", ent / log(2), 9, 6),
        ("position_and_sign", occupation(ent, 0.25), 9, 6),
        ("five_slots", ent / log(5), 12 / 5, 12 / 5),
        ("gauss_ceiling", budget / PHASE, 9, 6),
    ]:
        cases = {}
        for mode, rate, pace in (
            ("upper_stocks", 1 / 18, None),
            ("vacancies", 1 / 18, None),
            ("half_rate", 1 / 36, None),
            ("one_action", 1 / 18, 1.0),
        ):
            calibration = survey["upper_stocks" if mode == "one_action" else mode]
            factor = calibration["lower"]["inward_factor"]
            ratio = speed(factor, v3, rate, k / AREA, levels, pace)
            cases[mode] = dict(
                extra_v2_over_c2=ratio,
                excess_speed_kms=C * sqrt(ratio) / 1000,
                total_speed_kms=sqrt(point + C * C * ratio) / 1000,
                equivalent_acceleration_m_s2=(C * C * ratio) ** 2 / gm,
                short_log_one_total_kms=sqrt(point + C * C * ratio * sqrt(levels))
                / 1000,
            )
        items[label] = dict(
            active_per_owner=k,
            expected_number=k * count,
            minimum_electric_to_baryon_energy=PHASE * k * vlocal / 6 / budget,
            cases=cases,
        )
    # Universal bound for this finite menu on a homogeneous population in
    # the smooth continuation, averaged in radius over an octave.
    K = 0.003
    require(
        survey["upper_stocks"]["lower"]["max_response_norm_sampled"] < K,
        "Envelope failed on the tested menu",
    )
    rms = 2 * sqrt(budget / PHASE)
    ceiling = 2 * K * rms * (PHASE * 18 / PULSE) ** 2 / log(2)
    return dict(
        mass_solar=mass,
        radius_kpc=g["radius_kpc"],
        baryon_point_speed_kms=sqrt(point) / 1000,
        observed_speed_kms=g["speed_kms"],
        observed_error_kms=g["speed_error_kms"],
        budget_per_owner_planck=budget,
        nats_per_owner=ent,
        log_cutoff=levels,
        octave_ceiling_extra_v2_over_c2=ceiling,
        octave_ceiling_extra_kms=C * sqrt(ceiling) / 1000,
        cases=items,
    )


def simple(data):
    if isinstance(data, dict):
        return {k: simple(v) for k, v in data.items()}
    if isinstance(data, list):
        return [simple(v) for v in data]
    if isinstance(data, float):
        return 0.0 if abs(data) < 1e-14 else float(format(data, ".10g"))
    return data


def precision(data):
    if isinstance(data, dict):
        return {k: precision(v) for k, v in data.items()}
    if isinstance(data, list):
        return [precision(v) for v in data]
    if isinstance(data, float):
        return float(format(data, ".10g"))
    return data


def run():
    screen = run_path(str(SCREEN))["report"]()
    survey = calibration.readings()
    # Erase only roundoff-scale zeros in the detector calibration.
    for panel in survey.values():
        for name in ("unread", "ground"):
            for key in ("inward_factor", "point_source_mu_factor"):
                require(abs(panel[name][key]) < 1e-11, "Control response")
                panel[name][key] = 0.0
    forecasts = {g["name"]: predict(g, screen, survey) for g in galaxies()}
    require(len(forecasts) == 3, "Sample changed")
    return precision(
        dict(
            archive=manifest(),
            orbit_sha256=RAW,
            enrollment_sha256=ENROLLED,
            screen_sha256=sha256(SCREEN.read_bytes()).hexdigest(),
            stationary=stationary.compare(),
            chart_speed_per_tick=PULSE,
            chart_speed_in_capacity_units=PULSE
            * sqrt(float(screen["inputs"]["pixel"]) / AREA),
            electric_phase=PHASE,
            orientation_samples=120,
            calibration=simple(survey),
            galaxies=forecasts,
        )
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    report = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.verify:
        require(
            (HERE / "readings.json").read_text() == report,
            "Population calculation differs",
        )
        print(
            "Verified balanced stationary fields, calibrated releases and three outer rings."
        )
    else:
        print(report, end="")
