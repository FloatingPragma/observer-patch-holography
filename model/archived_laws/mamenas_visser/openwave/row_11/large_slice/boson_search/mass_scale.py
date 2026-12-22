"""Test the existing tree-level weak scale assignments on actual 10M bookings."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from math import hypot, pi, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.cosmology import C, PLANCK_CONSTANT, PLANCK_LENGTH
from model.experiments.mamenas_visser_family_measurements.gauge_bosons.mass import (
    __main__ as supplied_gauge,
)
from model.experiments.mamenas_visser_formation.center_clock import trace_angle
from model.experiments.mamenas_visser_formation.dynamic_slice import SHOTS, rotation

from ....row_22.archive_colour_families import measure as archive_reader


# PDG 2026 gauge and Higgs summary. The held W is only used after forecasting.
Z_ANCHOR_GEV = 91.1879
W_REFERENCE_GEV = 80.3625
ELECTRON_ANCHOR_MEV = 0.51099895069
JOULES_PER_GEV = 1.602176634e-10
HERE = Path(__file__).resolve().parent
FIRST_TRIPLET = slice(0, 3)
SECOND_TRIPLET = slice(3, 6)


def angles(pair, setting):
    turn = rotation(*pair, setting)
    np.testing.assert_allclose(turn.imag, 0, atol=1e-12, rtol=0)
    if np.max(np.abs(turn.real - np.eye(6))) < 1e-12:
        return 0.0, 0.0
    return tuple(float(trace_angle(turn[sector, sector].real))
                 for sector in (FIRST_TRIPLET, SECOND_TRIPLET))


def settings_by_geometry(owners):
    by_geometry = {key: Counter() for key in ("internal", "antipodal_gateway", "nonneighbor_gateway")}
    axes = law.port_vectors()[0]
    for owner in owners:
        banks = np.frombuffer(bytes.fromhex(owner["banks_hex"]), dtype="u1").reshape(1000, 33)
        pairs = [("internal", pair) for pair in law.LABELLING]
        for _, pair in owner["gateways"]:
            p, q = pair
            opposed = np.array_equal(axes[p], -axes[q])
            geometry = "antipodal_gateway" if opposed else "nonneighbor_gateway"
            pairs.append((geometry, tuple(pair)))
        for (geometry, pair), masks in zip(pairs, banks.T, strict=True):
            for mask, amount in Counter(masks.tolist()).items():
                count = min(mask.bit_count(), 4)
                by_geometry[geometry][(tuple(pair), count)] += amount
    return by_geometry


def compare_settings(settings):
    rotations = [(a, b, n) for (pair, count), n in sorted(settings.items())
                 for a, b in (angles(pair, count),) if a > 0]
    totals = [sum(row[i] * row[2] for row in rotations) for i in (0, 1)]
    ratios = sorted({round(b / a, 11) for a, b, _ in rotations})
    return {
        "archived_booking_posts": sum(settings.values()),
        "posts_with_positive_native_turn": sum(n for _, _, n in rotations),
        "positive_angle_sum_first_and_second_triplet": totals,
        "second_over_first_positive_angle_ratios": ratios,
    }


def weak_forecast(ratio):
    # wMass_value/zMass_normalized under the earlier material identification.
    return {
        name: Z_ANCHOR_GEV / hypot(1, ratio * weighting)
        for name, weighting in (("equal_endpoint_weight", 1), ("second_triplet_independent_pair", sqrt(2)))
    }


def check_port_table():
    """Bound the independent-pair forecast for any common nonnegative post weights."""
    axes, _ = law.port_vectors()
    minimum_ratio = float("inf")
    active = 0
    for p in range(len(axes)):
        for q in range(len(axes)):
            for count in range(SHOTS + 1):
                turn = rotation(p, q, count)
                blocks = [turn[s, s] for s in (FIRST_TRIPLET, SECOND_TRIPLET)]
                a, b = np.max(np.abs(np.angle(np.linalg.eigvals(blocks))), axis=1)
                if count == 0 or np.array_equal(axes[p], -axes[q]):
                    np.testing.assert_allclose([a, b], [0, 0], atol=1e-13)
                    continue
                assert a > 0 and b > 0
                active += 1
                minimum_ratio = min(minimum_ratio, float(b / a))
    np.testing.assert_allclose(minimum_ratio, ((1 + sqrt(5)) / 2) ** -2, rtol=0, atol=1e-13)
    return {
        "ordered_port_pairs": len(axes) ** 2,
        "bank_counts_per_pair_including_zero": SHOTS + 1,
        "active_pair_count_combinations": active,
        "minimum_active_second_over_first_angle": minimum_ratio,
        "independent_pair_upper_W_GeV": weak_forecast(minimum_ratio)["second_triplet_independent_pair"],
    }


def supplied_chart_scales():
    lepton = json.loads((HERE.parents[1] / "results.json").read_bytes())
    anchored = [
        {label: [ELECTRON_ANCHOR_MEV * x for x in band]
         for label, band in lab["independent_charts/64"]["recoil_ratios"].items()}
        for lab in lepton["summary"]
    ]
    gauge = json.loads(supplied_gauge.RESULT.read_bytes())
    z_bands = [
        next(row["fits"]["Z"]["held_rest"] for row in lab["rows"]
             if row["mesh"] == 128 and row["arm"] == "routed")
        for lab in gauge["labs"]
    ]
    hbar_gev_seconds = float(PLANCK_CONSTANT) / (2 * pi * JOULES_PER_GEV)
    planck_time = float(PLANCK_LENGTH / C)
    chart_seconds = [[hbar_gev_seconds * phase / Z_ANCHOR_GEV for phase in band]
                     for band in z_bands]
    return {
        "monitored_lepton_guide_electron_anchor_MeV": ELECTRON_ANCHOR_MEV,
        "monitored_lepton_guide_held_rest_MeV": anchored,
        "supplied_Z_chart_radians_per_tick": z_bands,
        "supplied_Z_chart_seconds_per_tick_if_anchored": chart_seconds,
        "Z_phase_per_tick_if_one_planck_time": Z_ANCHOR_GEV * planck_time / hbar_gev_seconds,
    }


def run():
    source = archive_reader.RECEIPT.read_bytes()
    doc = json.loads(gzip.decompress(source))
    original = json.loads(archive_reader.RUN.read_bytes())
    owners = doc["excerpts"]
    archive_reader.verify_excerpt(owners, original["archive"], doc["source"])
    groups = {geometry: compare_settings(settings)
              for geometry, settings in settings_by_geometry(owners).items()}
    assert sum(g["archived_booking_posts"] for g in groups.values()) == 132000
    assert groups["antipodal_gateway"]["posts_with_positive_native_turn"] == 0
    forecasts = {
        geometry: {str(ratio): weak_forecast(ratio) for ratio in group["second_over_first_positive_angle_ratios"]}
        for geometry, group in groups.items()
    }
    a, b = map(sum, zip(*(g["positive_angle_sum_first_and_second_triplet"] for g in groups.values()),
                        strict=True))
    prior_angle_ratio = b / a
    return {
        "source_receipt_sha256": sha256(source).hexdigest(),
        "source_core_rows": [owner["reported_row"] for owner in owners],
        "archive_geometry": groups,
        "pooled_replay_rule": "sum each triplet's positive angles over all posted bookings with unit post weights",
        "pooled_second_over_first_angle": prior_angle_ratio,
        "Z_anchor_GeV": Z_ANCHOR_GEV,
        "single_geometry_forecast_W_GeV": forecasts,
        "pooled_forecast_W_GeV": weak_forecast(prior_angle_ratio),
        "all_registered_port_pairs_and_bank_counts": check_port_table(),
        "held_W_reference_GeV": W_REFERENCE_GEV,
        "supplied_reference_controls": supplied_chart_scales(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
