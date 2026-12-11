"""Replay the common source evidence for OW-26 and OW-19 and their held tests."""

import argparse
from fractions import Fraction as Q
import json
from math import pi, sqrt
from pathlib import Path
from statistics import mean, median
import subprocess

from model.candidate_laws.interval_echo_published_records.spherical_dust import (
    exterior_reader, held_radii,
)
from ...row_26.interior_ruler import area_control
from ..modular_shell_response import rings
from . import boundary_readers, check, deep_curves, outside_bit, retained_records, source_composition

HERE = Path(__file__).resolve().parent
RESULT = HERE / "gravity-chain.json"


def acquired(module, filename, archive):
    stored = json.loads((HERE / filename).read_bytes())
    if archive is not None:
        current = json.loads(json.dumps(module.run(archive)))
        if current != stored:
            raise ValueError(f"Archive replay differs from {filename}")
    return stored


def sky():
    selection = rings.read()
    _, catalogue = rings.catalogue()
    panels = []
    for galaxy in selection["galaxies"]:
        name = galaxy["name"]
        by_radius = {r: (v, error, b) for r, v, error, b in catalogue[name]}
        ri, ro = (Q(str(r)) for r in galaxy["radii_kpc"])
        vi, di, bi = by_radius[ri]
        vo, do, bo = by_radius[ro]
        # In the OPH deep profile the excess squared speed is proportional to
        # sqrt(r*b), where b is the catalogue baryonic squared-speed reading.
        norm = sqrt(float(ri*bi))
        amplitude = [float(v*v-bi)/norm for v in (vi-di, vi, vi+di)]
        panels.append((name, vi, di, bi, vo, do, bo, sqrt(float(ro*bo)), amplitude))
    comparisons = []
    for name, vi, di, bi, vo, do, bo, outer_factor, amplitude in panels:
        # The comparison halo has M_extra proportional to radius, so its
        # excess squared speed stays constant between the same two rings.
        outer_squared = {
            "oph_inner": [float(bo) + outer_factor * a for a in amplitude],
            "isothermal_inner": [float(bo + v*v-bi) for v in (vi-di, vi, vi+di)],
        }
        other = [p[-1] for p in panels if p[0] != name]
        outer_squared["oph_other_galaxies"] = [
            float(bo) + outer_factor * median(a[i] for a in other) for i in range(3)
        ]
        forecasts = {}
        for label, values in outer_squared.items():
            low, center, high = map(sqrt, values)
            forecasts[label] = {
                "speed_km_s": round(center, 8),
                "absolute_error_km_s": round(abs(center - float(vo)), 8),
                "speed_intervals_overlap": low <= vo+do and high >= vo-do,
                "center_in_outer_interval": vo-do <= center <= vo+do,
            }
        comparisons.append({"galaxy": name, "outer_speed_km_s": float(vo),
                            "outer_speed_error_km_s": float(do), "forecasts": forecasts})
    summary = {}
    for label in comparisons[0]["forecasts"]:
        forecasts = [p["forecasts"][label] for p in comparisons]
        errors = [v["absolute_error_km_s"] for v in forecasts]
        summary[label] = {
            "overlapping_intervals": sum(v["speed_intervals_overlap"] for v in forecasts),
            "centers_inside_outer_error": sum(v["center_in_outer_interval"] for v in forecasts),
            "median_absolute_error_km_s": round(median(errors), 6),
            "mean_absolute_error_km_s": round(mean(errors), 6),
        }
    for label, original in (("oph_inner", "baryon_square_root_compatible"),
                            ("isothermal_inner", "linear_compatible")):
        if summary[label]["overlapping_intervals"] != selection[original]:
            raise ValueError("Speed forecast and independent enclosed-mass test disagree")
    closer = sum(row["forecasts"]["oph_inner"]["absolute_error_km_s"] <
                 row["forecasts"]["isothermal_inner"]["absolute_error_km_s"] for row in comparisons)
    return dict(galaxies=len(comparisons), oph_closer_than_isothermal=closer,
                summary=summary, comparisons=comparisons)


def local_regime():
    """Isotropic differential pull for two released bodies one astronomical unit apart."""
    # Eilers et al.'s Milky Way halo fit, in (GeV/c²)/cm³. Independent
    # local benchmarks below compare the ordinary exterior with published data.
    densities = (0.27, 0.30, 0.33)
    G = 6.67430e-11
    au = 149597870700
    solar_mu = 1.3271244e20
    gev_c2_kg = 1e9 * 1.602176634e-19 / 299792458**2
    solar_pull = solar_mu / au**2
    predictions = []
    for density in densities:
        rho = density * gev_c2_kg * 1e6
        gradient = 4*pi*G*rho/3
        predictions.append(dict(density_GeV_c2_per_cm3=density, gradient_per_s2=gradient,
                                inward_difference_m_s2=gradient*au,
                                fraction_of_solar_acceleration_at_au=gradient*au/solar_pull))
    return dict(
        separation_m=au, local_density_source="Eilers et al. 2019, externally fitted halo",
        solar_acceleration_at_au_m_s2=solar_pull, isotropic_density_contribution=predictions,
        ordinary_exterior_benchmarks=[
            dict(reading="Cassini gamma minus one", ordinary=0, observed=2.1e-5,
                 uncertainty=2.3e-5, absolute_residual_in_quoted_errors=round(2.1/2.3, 6)),
            dict(reading="S2 Schwarzschild precession factor", ordinary=1, observed=1.10,
                 uncertainty=0.19, absolute_residual_in_quoted_errors=round(0.10/0.19, 6)),
        ],
    )


def collect(archive=None):
    evidence = check.run()
    rim = acquired(outside_bit, "outside-bit.json", archive)
    boundary = acquired(boundary_readers, "boundary-readers.json", archive)
    composition = acquired(source_composition, "source-composition.json", archive)
    retained = acquired(retained_records, "retained-records.json", archive)
    if any(r["manifests"] != evidence["manifest_sha256"] for r in (rim, boundary, retained)):
        raise ValueError("Mismatched cuts for the native source and boundary")
    geometry = area_control()["panels"]
    for record in geometry.values():
        if (record["proper_volume_over_target"], record["null_path_and_coordinate_flight_time_ratio"],
            record["clock_rate_ratio_at_center_and_all_exterior_stations"],
            record["proper_radial_length_difference_at_all_exterior_stations"]) != ("1", "1", "1", "0"):
            raise ValueError("The three geometry controls must give the same station readings")
    dust = exterior_reader.run()
    exterior_reader.check_archive(dust, json.loads((exterior_reader.HERE / "exterior_reader.json").read_bytes()))
    readback = {name: [round(v["mu_from_clock_spacing"], 8),
                       round(v["mu_from_two_release_intervals"], 8)]
                for name, v in dust["readouts"].items()}
    return dict(
        reciprocal_seam={
            "release": evidence["release"], "manifests": rim["manifests"],
            "guard_observers": evidence["proper_rim"]["guard_owners"],
            "rim_station": rim["exterior_charge_observer"],
            "ordinary_rim": rim["calibrated_messages"]["rim_charge"],
            "native_retention_comparison": retained["native_messages"],
            "signed_recovery": retained["signed_recovery"],
            "half_retention": next(panel for panel in retained["retention"] if panel["retention"] == "1/2"),
            "source_in_ln2": evidence["proper_rim"]["modular_derivative_in_log_two"],
            "cold_error_limit_in_ln2": evidence["proper_rim"]["sufficient_combined_cold_error_in_log_two_strictly_below"],
            "hop_ruler": evidence["radial_transfer"],
            "independent_exchange_variances": [v["variance"] for v in composition["independent_and_repeated"]],
            "two_independent_signed_sources_in_ln2": composition["entropy"]["two_slope_in_ln2"],
        },
        continuum_ruler_control={k: round(v["proper_area_over_flat_area_at_target"], 10)
                                 for k, v in geometry.items()},
        spherical_dust_control={"clock_and_release_mass_lengths": readback, **held_radii.run()},
        local_observer=local_regime(),
        sparc={"table_sha256": evidence["galactic_shape"]["table2_sha256"], **sky(),
               "full_curve_test": deep_curves.all_curves()},
    )


def verify_lean():
    project = check.ROOT / "Lean"
    modules = ["TileCapacity", "SharedRecordGravity", "StaticMassFlux", "PerCutCollarComposition",
               "CollarScaleSaturation", "SparseRecordDefectWitness"]
    targets = ["ObserverPatchHolography.EinsteinBranch." + name for name in modules]
    subprocess.run(["lake", "build", *targets], cwd=project, check=True)
    for name in ("ProductSource.lean", "GravityChain.lean"):
        subprocess.run(["lake", "env", "lean", "-DwarningAsError=true", str(HERE/name)],
                       cwd=project, check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="mounted electric release observations directory")
    parser.add_argument("--lean", action="store_true", help="build all linked finite implications")
    parser.add_argument("--write", action="store_true", help="regenerate the comparison receipt")
    args = parser.parse_args()
    result = collect(args.archive)
    if args.write:
        RESULT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif result != json.loads(RESULT.read_bytes()):
        raise SystemExit("Gravity source replay differs from gravity-chain.json")
    if args.lean:
        verify_lean()
    native = result["reciprocal_seam"]
    print("Reciprocal Seam", native["ordinary_rim"]["joint_histories"], "joint reports,",
          "interior source", native["source_in_ln2"], "bit per preparation variation")
    print("Receiver retention and the residual modular contrast", native["native_retention_comparison"])
    print("Spherical dust clock and release mass lengths",
          result["spherical_dust_control"]["clock_and_release_mass_lengths"])
    print("Outer speeds for", result["sparc"]["galaxies"], "galaxies", result["sparc"]["summary"])
