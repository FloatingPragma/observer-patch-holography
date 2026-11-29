"""Recalculate the four observer studies and test matched changes to the records."""

import argparse
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from arrivals import decode_active, herald, public_words
from calorimetry_and_capacity import (
    assess_capacity,
    calibration,
    information,
    measure_overlap,
    paid_and_radar,
    read,
)
from horizon_and_sky import assess


def changes(g):
    local = g / "row19_overlap/source_work"
    a = read(local / "calorimetry.json")
    lab = a["labs"][1]
    n = a["n"]
    wa, wb = [
        calibration(
            port, lab["calibration"]["ordinary_contacts_per_standard"], a["bank"]
        )[0]
        for port in lab["calibration"]["ports"]
    ]
    means = []
    for arm in lab["arms"]:
        moment = np.asarray(arm[1]["integer_cross_moments"])
        decorrelated = np.outer(moment[:, 0].astype(float), moment[0, :]) / n
        assert np.array_equal(decorrelated[0, :], moment[0, :]) and np.array_equal(
            decorrelated[:, 0], moment[:, 0]
        )
        means.append(wa @ (decorrelated / n) @ wb)
    independent_price = -np.mean(a["source_price_interval"])
    unpaired = (means[0] - means[1]) * independent_price
    assert abs(unpaired) < 0.02
    capacity = read(g / "row26_stationarity/regional_capacity/capacity.json")
    n = capacity["blocks_per_challenge"]
    broken = []
    for p in capacity["panels"]:
        if p["name"] == "fixed_volume" and abs(p["t"]) == 1 / 32:
            val = 0.0
            for site in p["source_counts"]:
                accept = np.array(site["accept_by_challenge"])
                t = np.c_[accept, n - accept]
                # Independent permutation of outputs keeps both margins in expectation.
                random = np.outer(t.sum(axis=1), t.sum(axis=0)) / t.sum()
                assert np.array_equal(random.sum(axis=1), t.sum(axis=1))
                assert np.array_equal(random.sum(axis=0), t.sum(axis=0))
                val += information(random)
            broken.append(val)
    assert max(abs(v) for v in broken) < 1e-12
    shuffled = {}
    rng = np.random.default_rng(19627028)
    with ZipFile(g / "row27_metric/arrival_records/herald-records.zip") as z:
        for d in (0, 1):
            for c in (8, 9):
                flags = []
                private = []
                for release in (0, 1):
                    data = np.frombuffer(
                        z.read(f"d{d}-c{c}-r{release}"), dtype="<u2"
                    ).reshape(-1, 6)
                    selected = data[data[:, 0] == 40]
                    flags.extend(selected[:, 3] <= 64)
                    private.extend([bool(release)] * len(selected))
                private = rng.permutation(private)
                f = np.array(flags)
                balanced = (f[private].mean() + (~f[~private]).mean()) / 2
                shuffled[f"{d}:{c}"] = balanced
    assert max(abs(x - 0.5) for x in shuffled.values()) < 0.035
    # A smooth conserved continuation supplies the whole discrepancy by design;
    # the uniform extra stress is repulsive on the entire measured past.
    u = np.linspace(-10, 10, 2001)
    rho = np.where(u <= 0, 1, 1 / (1 + u * u))
    deriv = np.where(u <= 0, 0, -2 * u / (1 + u * u) ** 2)
    pressure = -rho - deriv / 3
    return dict(
        row19_decorrelated_nats=unpaired,
        row26_scrambled_decoder_information=broken,
        row27_shuffled_launch_balanced_accuracy=shuffled,
        row28_controlled_continuation_max_work_residual=float(
            np.max(np.abs(deriv + 3 * (rho + pressure)))
        ),
        row28_past_active_sign_in_surplus_units=float((rho + 3 * pressure)[0]),
    )


def main():
    p = argparse.ArgumentParser()
    p.add_argument(
        "--gravity",
        type=Path,
        default=Path(__file__).resolve().parents[3] / "gravity_geometry",
    )
    p.add_argument("--usb", type=Path)
    p.add_argument("--desi-cache", type=Path)
    args = p.parse_args()
    g = args.gravity
    local = g / "row19_overlap/source_work"
    arr = g / "row27_metric/arrival_records"
    print(
        json.dumps(
            dict(
                row19=dict(
                    calibration=measure_overlap(local), responses=paid_and_radar(local)
                ),
                row26=assess_capacity(g / "row26_stationarity/regional_capacity"),
                row27=dict(
                    source=herald(arr), cut=public_words(arr), active=decode_active(arr)
                ),
                row28=assess(
                    g / "row28_level/receiver_capacity", args.usb, args.desi_cache
                ),
                alterations=changes(g),
            ),
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
