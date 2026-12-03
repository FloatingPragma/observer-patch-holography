"""Join signed third-observer deliveries to independently recorded single-stock inertia."""


import argparse
import gzip
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

from model.candidate_laws.reciprocal_seam_history.inputs import archive_data
import sqlite3

import numpy as np
from scipy.linalg import expm

from ...openwave.row_01.regional_moments import calibrated_turns
from ..local_guide_register import FIELDS, SUMMARY, masses
from ..local_guide_register import lookup as booked_stock

HERE = Path(__file__).resolve().parent
RESULT = HERE / "lepton-candidates.json"
DB = (
    HERE.parents[1]
    / "openwave/row_02/defect_comparison/particle_catalogue/catalogue.sqlite3"
)
SHAPES = ("single_seam_dipole", "extended_balanced_path", "path_with_internal_face_sum")
QUERY = """SELECT d.source_offset, d.partner_offset, d.component_id, d.receiver_offset,
d.corrected_active, f.shape, f.lower_z, f.upper_z, t.source_star_sum, t.receiver_star_sum,
f.meter_lower_Q, f.meter_upper_Q, t.matching_exact_distinct_faces
FROM deliveries d JOIN footprints f USING(board, component_id)
JOIN transport t USING(board,component_id,receiver_offset)
WHERE d.board=? AND d.active_axis='Z' ORDER BY d.source_offset"""
ELECTRON = 0.51099895069
MUON = 105.6583755
TAU = 1776.93


def records(c, name):
    manifest = json.loads(SUMMARY.read_bytes())["board_measurements"][name]
    raw = gzip.decompress((SUMMARY.parent / manifest["per_source_file"]).read_bytes())
    assert sha256(raw).hexdigest() == manifest["per_source_expanded_sha256"]
    arr = np.frombuffer(raw, dtype=np.dtype(FIELDS))
    cover = json.loads((archive_data() / "catalogue-birth-coverage.json").read_bytes())
    buf = gzip.decompress(
        (archive_data() / cover["boards"][name]["descriptorDownload"]["file"]).read_bytes()
    )
    assert sha256(buf).hexdigest() == manifest["input_descriptors_sha256"]
    desc = np.frombuffer(
        buf, dtype=np.dtype([tuple(a) for a in cover["descriptorFields"]])
    )
    rows = c.execute(QUERY, (name,)).fetchall()
    ids = np.array([r[:4] for r in rows], dtype=np.int64)
    ix = np.searchsorted(arr["source"], ids[:, 0])
    assert np.all(arr["source"][ix] == ids[:, 0]) and np.all(
        desc["source"][ix] == ids[:, 0]
    )
    assert np.all(desc["partner"][ix] == ids[:, 1]) and np.all(
        desc["record"][ix] == ids[:, 2]
    )
    assert len(np.unique(ids[:, 3])) == len(rows)
    ent, edge = masses(arr[ix])
    full = {
        "row_digest": sha256(
            json.dumps(rows, separators=(",", ":")).encode()
        ).hexdigest(),
        "guide_register_digest": manifest["per_source_expanded_sha256"],
        "signed_third_observer_deliveries": len(rows),
    }
    sign = np.array([r[4] for r in rows])
    groups = np.array([SHAPES.index(r[5]) if r[5] in SHAPES else -1 for r in rows])
    # A source-resolved sign is primary. Restrict the family comparison to
    # footprints with no recorded opposite sign, keeping both-sign ones accounted for.
    pure = np.array([r[7] == 0 if r[4] == 0 else r[6] == 0 for r in rows])
    report = {}
    for val, tag in ((0, "archived_lower_only"), (1, "archived_upper_only")):
        sub = (sign == val) & pure
        report[tag] = {}
        for g, key in enumerate(SHAPES):
            mask = sub & (groups == g)
            report[tag][key] = {
                "count": int(mask.sum()),
                "mean_finite_entropy_inertia": float(ent[mask].mean()),
                "mean_finite_direct_inertia": float(edge[mask].mean()),
            }
        report[tag]["excluded_rare_branched_sources"] = int(sum(sub & (groups == -1)))
    full["pure_receipt_cohorts"] = report
    full["both_sign_footprint_receipts"] = int((~pure).sum())
    return (
        full,
        rows,
        {
            "sign": sign,
            "shape": groups,
            "pure": pure,
            "frame": arr["ring_id"][ix],
            "entropy": ent,
            "direct": edge,
        },
    )


def transfer(train, test, val, kind, shift):
    x = (train["sign"] == val) & train["pure"] & (train["shape"] >= 0)
    y = (test["sign"] == val) & test["pure"] & (test["shape"] >= 0)
    a, b = train["shape"][x], test["shape"][y]
    m = train["entropy"][x] + shift * (a == 2)
    observed = test[kind][y] + shift * (b == 2)
    fitted = np.array([m[a == i].mean() for i in range(len(SHAPES))])
    common = m.mean()
    baseline = float(np.sum((observed - common) ** 2))

    def gain(labels):
        return float(baseline - np.sum((observed - fitted[labels]) ** 2))

    value = gain(b)
    slots = test["frame"][y]
    partitions = [np.flatnonzero(slots == i) for i in np.unique(slots)]
    rng = np.random.default_rng(202612020313 + val)
    null = []
    for _ in range(999):
        fake = b.copy()
        for selected in partitions:
            fake[selected] = rng.permutation(b[selected])
        null.append(gain(fake))
    return {
        "training_sources": len(a),
        "held_out_sources": len(b),
        "injected_units_in_interior_path": shift,
        "common_training_mass": float(common),
        "shape_training_mass": fitted.tolist(),
        "held_out_rms_common": sqrt(baseline / len(b)),
        "held_out_rms_separate_shapes": sqrt((baseline - value) / len(b)),
        "observed_summed_squared_error_improvement": value,
        "frame_matched_shuffle_central_95": np.quantile(null, [0.025, 0.975]).tolist(),
        "one_sided_shuffle_p": (1 + sum(v >= value for v in null)) / (1 + len(null)),
        "electron_anchored_test_mev_by_shape": [
            ELECTRON * float(observed[b == i].mean() / common) for i in range(3)
        ],
    }


def exemplar(rows, component):
    row = next(r for r in rows if r[2] == component)
    return {
        "source": row[0],
        "birth_partner": row[1],
        "surface_component": row[2],
        "third_receiver": row[3],
        "archived_tag": "lower" if row[4] == 0 else "upper",
        "shape": row[5],
        "lower_Q": row[10],
        "upper_Q": row[11],
        "source_and_receiver_contour_sums": list(row[8:10]),
        "exact_matching_distinct_faces": row[12],
    }


def hole_control(source):
    booked = booked_stock("l202", source)
    ring = booked["ring"]["cycle"]
    length = len(ring)

    def one_defect(occupied_background):
        matrix = np.zeros((length, length))
        for i in range(length):
            word = np.full(length, occupied_background)
            word[i] = 1 - occupied_background
            for a in range(length):
                b = (a + 1) % length
                if word[a] == word[b]:
                    continue
                assert (word[a] - word[b]) ** 2 == 1
                dst = b if a == i else a
                matrix[i, i] += 8.5
                matrix[dst, i] -= 0.5
        return matrix

    particle = one_defect(0)
    hole = one_defect(1)
    assert np.array_equal(particle, hole)
    release = expm(-1j * hole)[:, 0]
    rng = np.random.default_rng(202612020315)
    shots = 2**18
    counts = rng.multinomial(shots, abs(release) ** 2)
    turns, weights, which = calibrated_turns()
    assert which[0] == 0 and which[5] == -3
    deltas = []
    pointer = {}
    for name, imag in (
        ("vacant", np.zeros(len(weights))),
        ("lower_stock", turns[:, 1, 1].imag),
    ):
        clicked = rng.binomial(shots, (1 + imag) / 2)
        reading = float(weights @ (2 * clicked / shots - 1))
        pointer[name] = {
            "bright_counts_per_word": clicked.tolist(),
            "charge_reading": reading,
        }
        deltas.append(reading)
    # Sum of independent, individually bounded signed detector variables for
    # two tag/reference arms. Two-sided 99% radius for this difference.
    radius = sqrt(4 * log(200) * float(weights @ weights) / shots)
    return {
        "source_index": source,
        "birth": booked["birth"],
        "cycle": ring,
        "lower_filled_reference_sites": length,
        "adjacent_site": ring[1],
        "counts_after_one_unforced_guide_exposure": counts.tolist(),
        "filled_reference_vacancy_counts": 0,
        "issued_localization_runs": shots,
        "adjacent_arrival_probability": float(abs(release[1]) ** 2),
        "signed_meter_trials_per_word": shots,
        "vacancy_and_lower_meter": pointer,
        "measured_local_hole_excess_charge": deltas[0] - deltas[1],
        "charge_99_radius": radius,
        "equal_one_particle_and_one_hole_hamiltonians": True,
        "reference": "Ten occupied lower stocks in the matched reference. Park all external bonds. An independently supplied empty address on this filled reference is a positively charged hole.",
    }


def run():
    result = {}
    with sqlite3.connect("file:" + str(DB) + "?mode=ro", uri=True) as c:
        for name in ("l13", "l202"):
            result[name] = records(c, name)
    train, test = result["l13"][2], result["l202"][2]
    comparisons = {}
    for val, label in ((0, "archived_lower"), (1, "archived_upper_control")):
        comparisons[label] = {}
        for kind in ("entropy", "direct"):
            comparisons[label][kind] = [
                transfer(train, test, val, kind, shift) for shift in (0, 0.01)
            ]
            assert comparisons[label][kind][1]["one_sided_shuffle_p"] <= 0.01
    return {
        "cohorts": {k: v[0] for k, v in result.items()},
        "selection_shapes": SHAPES,
        "prediction_tests": comparisons,
        "preexisting_lower_exemplars": [
            exemplar(result["l202"][1], c)
            for c in (4293383343, 4391485517, 4290841757, 4290827250)
        ],
        "upper_receipt_with_charge_and_matching_nonzero_contour_sums": exemplar(
            result["l202"][1], 4826270652
        ),
        "positive_hole_control": hole_control(1431127786),
        "electron_scale_mev": ELECTRON,
        "muon_and_tau_ratios": [MUON / ELECTRON, TAU / ELECTRON],
        "scope": "Actual signed Z receipts receive an immutable native source, birth partner, footprint, and third receiver. Independently commissioned guide assays weigh the known lower stock re-prepared on those births. The upper-tag group controls for the original archive sign; it does not represent a fresh upper-stock guide mass measurement.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.loads(json.dumps(run(), allow_nan=False))
    if args.verify:
        if result != json.loads(RESULT.read_bytes()):
            raise ValueError("Lepton comparison changed")
        print(
            "Verified linked sources, held-out tests and sensitivity controls, and positively charged hole preparation."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
