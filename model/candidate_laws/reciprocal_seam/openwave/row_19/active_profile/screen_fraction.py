"""Which deficit of a reciprocal aperture would account for motion and shear?"""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import log, pi, sqrt
from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.optimize import lsq_linear

from ...experiments.screen_population import forecast
from ...row_26.operational_coarea.consensus_code import instrument as optics
from ...row_29.forced_step.forced_step import sphere_chart
from . import horizon
from .star_response import HERE, require

C = forecast.C
ARCHIVE = Path(
    "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
)
CENTER = 59
EDGE = (57, 77)
BETA = 3 / 5
GAMMA2 = 25 / 16


def masks():
    w, _ = optics.release(1, CENTER, ARCHIVE)
    peers = optics.ordering(w, CENTER, 0)
    require(peers == [57, 58, 56], "Address order changed")
    outer = optics.neighbourhood(w, CENTER, peers)
    cards = []
    panel = []
    for k in range(3):
        sealed = optics.enroll(w, CENTER, peers[k])
        chart = sphere_chart(
            "Level 1", "two enrolled", w["peers"], w["back"], sealed["enrolled"]
        )

        # Common corner opposite 57, read at both exterior seams.
        def faces(edge):
            return {f for f, _ in chart.sides[chart.index[edge]]}

        common = faces((40, 56)) & faces((41, 58))
        require(len(common) == 1, "Lost selected sheet")
        selected = next(iter(common))
        inbound = [faces((peer, CENTER)) for j, peer in enumerate(peers) if j != k]
        require(inbound[0] == inbound[1] and selected in inbound[0], "Aperture changed")
        selected_area = chart.areas[selected]
        both = sum(chart.areas[i] for i in inbound[0])
        require(
            selected_area == (1 if k == 0 else 2) and both == 3, "Missing complement"
        )
        rows = []
        for word in optics.openings(k):
            sites, bonds = optics.regional_input(CENTER, peers, outer, k, word)
            energy = optics.star_energy(sites, bonds)
            items = dict(zip(bonds, energy, strict=True))
            for edge in ((57, 77), (57, 54)):
                require(
                    items[edge][0] == 8 * (2 - selected_area), "Vacancy witness changed"
                )
            regional = sum(a + b + c / 18 for a, b, c in energy)
            rows.append(regional)
            panel.append((int(k == 0), regional))
        cards.append(
            dict(
                closed=peers[k],
                accepted=len(rows),
                opposite_area=int(selected_area),
                companion_area=int(both - selected_area),
                mean_work=str(sum(rows) / len(rows)),
            )
        )
    n = len(panel)
    x0 = Q(sum(y for y, _ in panel), n)
    E = sum(w for _, w in panel) / n
    variance = sum((w - E) ** 2 for _, w in panel) / n
    covariance = sum((y - x0) * (w - E) for y, w in panel) / n
    slope = covariance / (x0 * (1 - x0))
    require(x0 == Q(1, 15) and slope == Q(965, 84), "Changed pilot or work contrast")
    # Exact projection of the signed tile score off total regional energy.
    adjusted = [(y - x0) - covariance * (w - E) / variance for y, w in panel]
    residual = sum(t * t for t in adjusted) / n
    require(
        sum(adjusted) == 0
        and sum(t * w for t, (_, w) in zip(adjusted, panel, strict=True)) == 0,
        "Energy projection failed",
    )
    require(
        residual == sum(t * y for t, (y, _) in zip(adjusted, panel, strict=True)) / n,
        "Wrong information response",
    )
    return dict(
        manifest_sha256=optics.run.MANIFESTS[1],
        journal_sha256=optics.JOURNALS[1],
        cards=cards,
        accepted=n,
        x0=str(x0),
        hexagons_per_tile=str(2 - x0),
        work_contrast=str(slope),
        free_variance=str(x0 * (1 - x0)),
        variance_fixing_total=str(residual),
        variance_fixing_57_77="0",
        projected_min_max=[str(min(adjusted)), str(max(adjusted))],
    )


def shear(data, a0):
    """A fixed normalization and no pressure. Unknown pair weights within each bin."""
    low = np.array(data["lower_bin_edge_m_s2"])
    keep = low >= 1e-13
    mid = np.array(data["g_bar_m_s2"])[keep]
    low = low[keep]
    high = 2 * mid - low
    obs = np.array(data["tangential_esd"])[keep]
    cov = np.array(data["covariance"])[np.ix_(keep, keep)]
    norm = np.linalg.inv(np.linalg.cholesky(cov))
    require(len(obs) == 6, "Isolation bins changed")

    def signal(g):
        return (4 * g / pi + np.sqrt(a0 * g)) / horizon.FOUR_G

    def deviation(q):
        return float(np.sum((norm @ (obs - q)) ** 2))

    floor, ceiling = signal(low), signal(high)
    result = lsq_linear(
        norm, norm @ obs, bounds=(floor, ceiling), method="bvls", tol=1e-13
    )
    require(result.success, "Failed within-bin control")
    # Survey means use the same positive inverse-diagonal weights as the horizon work.
    weights = 1 / np.diag(cov)
    weights /= weights.sum()
    return dict(
        observed_weighted=float(weights @ obs),
        statistical_error=sqrt(weights @ cov @ weights),
        predicted_weighted=float(weights @ signal(mid)),
        lowest_weighted=float(weights @ floor),
        predicted_bins=signal(mid).tolist(),
        centre_chi2=deviation(signal(mid)),
        best_within_bin_distance2=deviation(result.x),
    )


def kl_cost(p, x):
    # Stable small-contrast series for D(p+x || p), including its sign asymmetry.
    require(
        abs(x) < p / 10 and p < 0.5,
        "Use the full divergence outside the small-bias range",
    )
    return sum(
        x**k * ((-1) ** k / p ** (k - 1) + 1 / (1 - p) ** (k - 1)) / (k * (k - 1))
        for k in range(2, 9)
    )


def kl_displacement(p, target, sign):
    small = sqrt(2 * p * (1 - p) * target)
    lo, hi = 0, 2 * small
    for _ in range(60):
        mid = (lo + hi) / 2
        if kl_cost(p, sign * mid) > target:
            hi = mid
        else:
            lo = mid
    require(abs(kl_cost(p, sign * mid) / target - 1) < 1e-10, "Divergence cost differs")
    return sign * mid


def decoder_controls():
    """Separate an invariant scalar, a current, a cold source and a radial light pair."""
    result = []
    for gamma in (Q(5, 4), Q(5, 3)):
        row = dict(gamma=str(gamma))
        for name, value in (
            ("unchanged_code", Q(1)),
            ("number_current", gamma),
            ("dust", gamma**2),
            ("radial_beams", 2 * gamma**2 - 1),
        ):
            row[name] = str((value - gamma**2) / (gamma**2 - 1))
        result.append(row)
    return result


def unit_comparison(screen):
    """Full hexagon area from three proposed absolute calibrations."""
    regular = 3 * sqrt(3)
    calibrated = 4 * log(7)
    pixel = 2 * float(screen["inputs"]["pixel"])
    return {
        name: dict(
            area_planck_squared=area,
            optical_tick_over_planck=sqrt(area / regular),
            converse_gravity_over_G=area / calibrated,
        )
        for name, area in (
            ("c6_optical", regular),
            ("ordinary_eta", calibrated),
            ("two_pixels", pixel),
        )
    }


def galaxy(g, screen, panel):
    p = float(Q(panel["x0"]))
    area = 2 - p
    fixed = float(Q(panel["variance_fixing_total"]))
    R = float(screen["level202"]["R_dS_m"])
    lp = float(screen["inputs"]["planck_length_m"])
    gm = (0.8 * g["stellar_unit_msun"] + g["helium_hi_msun"]) * forecast.GM_SUN
    v_b2 = gm / (forecast.KPC * g["radius_kpc"])
    ratio = gm / (C**2 * R)
    nat = 2 * ratio * area * log(7)
    count = pi * (R / lp) ** 2 / (area * log(7))
    require(
        abs(nat * count / (2 * pi * R * gm / (lp**2 * C**2)) - 1) < 1e-12,
        "Price conversion",
    )
    # q=1/18 in exchange units and c4 phase=1/108 per tick per squared third.
    tick_length = lp * sqrt(4 * log(7) / (3 * sqrt(3)))
    gap_planck = float(Q(panel["work_contrast"])) / 6 * lp / tick_length
    per_tile_energy = gm / (lp * C**2 * count)
    free = kl_displacement(p, nat, 1)
    opposite = kl_displacement(p, nat, -1)
    trials = {}
    for label, bias in (
        ("divergence_positive", free),
        ("divergence_negative", opposite),
        ("divergence_fixed_total_leading", sqrt(2 * nat * fixed)),
        ("signed_first_variation", nat / log(7)),
        ("direct_regional_price", per_tile_energy / gap_planck),
        ("matched_witness_or_complete_sheet", 0),
    ):
        delta = 3 * bias / (2 * area)
        predicted = v_b2 + C**2 * delta
        trials[label] = dict(
            bias=bias,
            spatial_mass_length_over_radius=delta,
            extra_v2_kms2=delta * (C / 1000) ** 2,
            cold_total_speed_kms=sqrt(predicted) / 1000 if predicted > 0 else None,
        )
    # Diagnostic only. This is what the two boosted observers must report
    # to account for the measured speeds using the preassigned spatial mass.
    v2 = trials["divergence_positive"]["extra_v2_kms2"]
    implied = []
    for z in (-1, 0, 1):
        speed = g["speed_kms"] + z * g["speed_error_kms"]
        w = (speed**2 - v_b2 / 1e6) / v2 - 1
        implied.append(
            dict(
                at_error=z,
                radial_pressure_to_density=w,
                boost_ratio=GAMMA2 * (1 + BETA**2 * w),
                lensing_to_cold_fraction=1 + w / 2,
            )
        )
    return dict(
        radius_kpc=g["radius_kpc"],
        observed_kms=g["speed_kms"],
        speed_error_kms=g["speed_error_kms"],
        point_mass_kms=sqrt(v_b2) / 1000,
        nats_per_tile=nat,
        paid_energy_per_tile_planck=per_tile_energy,
        free_kl_work_over_baryon_energy=free * gap_planck / per_tile_energy,
        free_signed_nats_over_budget=free * log(7) / nat,
        paired_rate_speed_kms=sqrt(v_b2 / 1e6 + v2 / 2),
        paired_rate_fixed_total_speed_kms=sqrt(
            v_b2 / 1e6 + trials["divergence_fixed_total_leading"]["extra_v2_kms2"] / 2
        ),
        exact_tangential_ratio=(v_b2 + v2 * 1e6 / 2) / (4 * C**2),
        trials=trials,
        required_stress_on_positive_branch=implied,
    )


def run():
    panel = masks()
    screen = run_path(str(horizon.SCREEN))["report"]()
    radius = float(screen["level202"]["R_dS_m"])
    area = float(Q(panel["hexagons_per_tile"]))
    records = horizon.LENSES.read_bytes()
    require(sha256(records).hexdigest() == horizon.LENS_PIN, "Changed shear profiles")
    data = json.loads(records)["profiles"]
    models = {}
    for key in ("free_variance", "variance_fixing_total", "variance_fixing_57_77"):
        v = float(Q(panel[key]))
        a0 = 9 * v * log(7) / area * C**2 / radius
        models[key] = dict(
            a0_m_s2=a0,
            a0_over_horizon=a0 * radius / C**2,
            shear={name: shear(data[name], a0) for name in ("KiDS-bright", "GAMA")},
        )
    paired = models["free_variance"]["a0_m_s2"] * (3 / 4) ** 2
    orbit = {g["name"]: galaxy(g, screen, panel) for g in forecast.galaxies()}
    low = max(
        g["required_stress_on_positive_branch"][0]["radial_pressure_to_density"]
        for g in orbit.values()
    )
    high = min(
        g["required_stress_on_positive_branch"][-1]["radial_pressure_to_density"]
        for g in orbit.values()
    )
    require(low > high, "Stress intervals changed")
    return forecast.precision(
        dict(
            panel=panel,
            horizon_radius_m=radius,
            absolute_units=unit_comparison(screen),
            conditional_clock="ordinary_eta",
            forecast=models,
            lens_sha256=horizon.LENS_PIN,
            input_sha256=forecast.RAW,
            selection_sha256=forecast.ENROLLED,
            galaxies=orbit,
            required_stress_interval=dict(common_lower=low, common_upper=high),
            radial_boost_pressure_ratios=decoder_controls(),
            paired_rate_shear={
                name: shear(data[name], paired) for name in ("KiDS-bright", "GAMA")
            },
        )
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if cli.parse_args().verify:
        require(
            data == (HERE / "screen-fraction.json").read_text(),
            "Changed screen fraction",
        )
        print(
            "Verified the 105 vacancy witnesses, conditional area forecasts and stress tests"
        )
    else:
        print(data, end="")
