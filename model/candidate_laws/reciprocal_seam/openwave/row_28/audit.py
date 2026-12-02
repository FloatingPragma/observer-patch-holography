"""Evaluate the conditional horizon prediction and audit the certified v3 journal."""

import argparse
from decimal import Decimal
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np

from model.cosmology import postdictions
from model.executable_model.spherical_carrier import SphericalCarrier


HERE = Path(__file__).resolve().parent
CANDIDATES = HERE.parents[2]
SKY = CANDIDATES / "mamenas_visser/openwave/gravity_geometry/row28_level"
SLICE = HERE.parents[1] / "v3/runs/level202-r3000"


def journal_coverage():
    receipt = json.loads((SLICE / "level202-central.json").read_text())
    path = SLICE / receipt["journal"]
    with path.open("rb") as source:
        digest = file_digest(source, "sha256").hexdigest()
    if digest != receipt["journal_file_sha256"]:
        raise ValueError("The central receiver journal differs from its registered digest")
    with np.load(path, allow_pickle=False) as data:
        offsets = data["offset_delta"]
        versions = np.cumsum(data["version_delta"], dtype=np.int32)
        if not (len(offsets) == len(data["port_and_load"]) == len(versions) == receipt["origin_count"]):
            raise ValueError("The journal does not cover the registered number of readings")
        if (int(versions.min()), int(versions.max()) + 1) != (0, receipt["first_halo_version"]):
            raise ValueError("Selected arrivals extend outside the certified observer window")
        # Native origin keys are sorted. A zero delta after the first row repeats a key.
        repeats = int(np.count_nonzero(offsets[1:] == 0))
    return {
        "receiver": receipt["observer_native_address"],
        "core_radius": receipt["core_radius"],
        "last_certified_version": int(versions.max()),
        "first_halo_version": receipt["first_halo_version"],
        "distinct_initial_origins": len(offsets) - repeats,
        "repeated_origin_entries": repeats,
        "journal_sha256": digest,
    }


def audit():
    comparisons = json.loads((SKY / "results.json").read_text())
    sky_window = next(r for r in comparisons["sound_ruler_free_clock_comparison"]
                      if r["joint_coverage_at_least"] == 0.99)
    bounds = [Decimal(str(x)) for x in sky_window["H_Lambda_interval_km_s_Mpc"]]
    levels = {}
    for level in (201, 202, 203):
        prediction = postdictions(SphericalCarrier(level), matter_fraction=None)["conditional_vacuum"]
        rate = prediction["H_Lambda_km_s_Mpc"]
        levels[str(level)] = {
            "inside_99_percent_distance_and_age_interval": bounds[0] <= rate <= bounds[1],
            "Lambda_m_minus_2": str(prediction["Lambda_m_minus_2"]),
            "H_Lambda_km_s_Mpc": str(rate),
            "vacuum_acceleration_per_second2": str(prediction["vacuum_acceleration_per_second2"]),
        }
    posterior = json.loads((SKY / "posterior.json").read_text())["combined"]
    curvature = postdictions()["conditional_vacuum"]["Lambda_lP2"]
    residual = (curvature * 10**122 - Decimal(str(posterior["mean"]))) / Decimal(str(posterior["standard_deviation"]))
    return {
        "law": "Reciprocal Seam v3",
        "physical_branch": "Calibrated cell area and whole-screen de Sitter horizon. Expansion rate uses a spatially flat, expanding vacuum Einstein solution and comoving proper time.",
        "astronomical_H_Lambda_interval_km_s_Mpc": [str(x) for x in bounds],
        "calibrated_levels": levels,
        "level202_offset_from_flat_BAO_CMB_posterior_mean_in_SD": round(float(residual), 6),
        "central_v3_journal": journal_coverage(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = audit()
    if args.verify:
        if result != json.loads((HERE / "results.json").read_text()):
            raise SystemExit("Recomputed cosmology audit differs from the registered result")
    else:
        print(json.dumps(result, indent=2))
