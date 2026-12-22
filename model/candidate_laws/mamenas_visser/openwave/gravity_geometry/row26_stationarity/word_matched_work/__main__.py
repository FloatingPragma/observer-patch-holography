"""Match complete source words before comparing range and controller work."""

import argparse
import gzip
from hashlib import sha256
from importlib import import_module
import json
from math import log, sqrt
from pathlib import Path
import sys

import numpy as np

from ..controller_volume import measure as controller

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json.gz"
LONG_CENTER = (
    HERE.parents[2]
    / "submission_readiness/new_material/archive_data/center.records.json"
)
STARTS = 2**35
SEEDS = (269827, 269849)
ARMS = tuple(sorted({0, *controller.STRAINS, *(-a for a in controller.STRAINS)}))
OUTCOMES = ("matched_minus", "matched_plus", "crossing_minus", "crossing_plus")


def source_law(bench, a):
    """Keep the class, sign and disposition at fixed original source word."""
    p = bench.ORDINARY_GATE / (2 * len(bench.P0))
    plus = [(7 + mean) / 12 for mean in (bench.MATCHED, bench.CROSSING)]
    offer = p[:, None] * np.array((1 - plus[0], plus[0], 1 - plus[1], plus[1])).T
    keep = np.array((0.5 + a * (-7 - bench.RHO), 0.5 + a * (5 - bench.RHO), 0.5, 0.5))
    refused, active = offer * (1 - keep), offer * keep
    return refused, active


def matching(bench, a, common):
    factor = 1 + a * bench.BASIS[:, 0]
    accepted = source_law(bench, a)[1].sum(axis=1)
    np.testing.assert_allclose(
        accepted, bench.ORDINARY_GATE.mean() / 2 * bench.P0 * factor, atol=1e-16
    )
    keep = common / factor
    assert 0 < min(keep) <= max(keep) <= 1
    return keep


def word_moments(words, bench):
    equal = (words @ bench.PAIR + words.sum()) / (2 * words.sum())
    class_equal = [equal[bench.MATCH], equal[~bench.MATCH]]
    return [float(np.mean(v)) * 2 - 1 for v in class_equal]


def word_meter(rng, probabilities, keep, veto, bench):
    refused, active = probabilities
    passed = active * keep[:, None]
    lost = active - passed
    flat = np.r_[veto, refused.ravel(), lost.ravel(), passed.ravel()]
    bank = rng.multinomial(STARTS, flat)
    veto_records = bank[: len(veto)]
    split = bank[len(veto) :].reshape((3, len(keep), 4))
    assert int(veto_records.sum()) + int(split.sum()) == STARTS
    active_words = split[1:].sum(axis=(0, 2))
    matched_words = split[-1].sum(axis=1)
    # Each plus-triggered pulse borrows the same rung. Read both
    # residue and supply on an independent calibration of the meter.
    read = {}
    for k, value in (
        ("matched_plus_admit", int(split[1:, :, 1].sum())),
        ("matched_plus_refuse", int(split[0, :, 1].sum())),
        ("matched_plus_all", int(split[:, :, 1].sum())),
    ):
        read[k] = {
            mode: controller.work_readout(np.array([value]), np.array([1]), mode)
            for mode in ("dump", "recover")
        }
    # Simultaneous bound over all subsets of the finite source words.
    n = int(matched_words.sum())
    tv_bound = sqrt((len(keep) * log(2) + controller.FAMILY_LOG) / (2 * n))
    tv = np.abs(matched_words / n - bench.P0).sum() / 2
    assert tv < tv_bound
    return {
        "matched_word_reference_total_variation": float(tv),
        "matched_word_reference_total_variation_bound": tv_bound,
        "original_kept_count": int(active_words.sum()),
        "veto_by_mask": veto_records.tolist(),
        "word_flag_counts": split.tolist(),
        "ordinary_word_moments": word_moments(active_words, bench),
        "matched_word_moments": word_moments(matched_words, bench),
        "word_matching_count": int(matched_words.sum()),
        "matched_plus_kept_after_matching": int(split[-1, :, 1].sum()),
        "controller": read,
    }


def volume_ranges(acquisitions, calibration, sizes, laws, reads):
    """Carry word sampling and the independent stop counters into each length."""
    tick_error = reads.tick_radius(controller.RANGES)
    first, second = (
        [reads.estimate(v["range"], tick_error) for v in menu] for menu in calibration
    )
    scales = [a / b for a, b in zip(first, second, strict=True)]
    result = {}
    for a, menus in acquisitions.items():
        word_error = sqrt(controller.FAMILY_LOG / (2 * sizes[a]))
        measured = []
        for menu, stop_words in zip(menus, controller.STOP_WORDS, strict=True):
            lengths = []
            for d, value in enumerate(menu):
                # The probability of equal tags mixes the two conditional waits.
                wait = [0.5 / laws[d, eq][list(stop_words)].sum() for eq in (0, 1)]
                length_error = tick_error + abs(wait[1] - wait[0]) * word_error
                lengths.append(reads.estimate(value["range"], length_error))
            measured.append(lengths)
        measured[1] = [x * scale for x, scale in zip(measured[1], scales, strict=True)]
        result[a] = [
            controller.interval(reads.shape(reads.Jet(x), reads.Jet(y))[1].v)
            for x, y in measured
        ]
    return result


def compare(banks, chart, meter):
    error = sqrt(controller.FAMILY_LOG / (2 * STARTS))
    p = [bank["word_matching_count"] / STARTS for bank in banks]
    plus = [bank["matched_plus_kept_after_matching"] / STARTS for bank in banks]
    rate = [
        (max(0, s - error) / (n + error), (s + error) / (n - error))
        for s, n in zip(plus, p, strict=True)
    ]
    delta = controller.difference(*rate)
    assert delta[0] > 0
    gap = meter["gap_interval"]
    assert gap[0] > 0
    raw = {}
    for menu in banks[0]["controller"]:
        high, low = [bank["controller"][menu] for bank in banks]
        assert all(x["recover"]["final_supply_loss"] == 0 for x in (high, low))
        delta_rungs = (high["dump"]["dump_rungs"] - low["dump"]["dump_rungs"]) / STARTS
        band = [delta_rungs - 2 * error, delta_rungs + 2 * error]
        raw[menu] = [float(f(np.outer(band, gap))) for f in (np.min, np.max)]
    assert raw["matched_plus_admit"][0] > 0 > raw["matched_plus_refuse"][1]
    assert raw["matched_plus_all"][0] <= 0 <= raw["matched_plus_all"][1]
    return {
        "raw_work_difference_per_fair_start": raw,
        "matched_plus_cost_per_matched_word_difference": (
            np.array(delta) * gap
        ).tolist(),
        "matched_chart_volume_contrasts": chart,
    }


def center_control(bench):
    payload = LONG_CENTER.read_bytes()
    fingerprint = sha256(payload).hexdigest()
    (expected,) = [
        line.split()[0]
        for line in LONG_CENTER.with_name("archive.sha256").read_text().splitlines()
        if line.split()[-1] == LONG_CENTER.name
    ]
    assert expected == fingerprint
    document = json.loads(payload)
    owner = str(document["run"]["center"])
    [match] = [entry for entry in document["owners"] if str(entry["owner"]) == owner]
    value = match["sector_word"]
    signs = 1 - 2 * ((int(value) >> np.arange(12)) & 1)
    np.testing.assert_array_equal(bench.SPINS[int(value)], signs)
    w = int(value)
    # Test every possible stopped-clock word on each actual seam class.
    laws, _, _ = bench.signs()
    records = []
    common = min(float(np.min(1 + a * bench.BASIS[:, 0])) for a in ARMS) - 1 / 1024
    for a in (-1 / 32, 1 / 32):
        refused, active = source_law(bench, a)
        filtered = matching(bench, a, common)[w] * active[w]
        records.append(
            {
                "strain": a,
                "emitted_given_word": float(
                    active[w].sum() / (active[w] + refused[w]).sum()
                ),
                "matched_given_word": float(
                    filtered.sum() / (active[w] + refused[w]).sum()
                ),
            }
        )
    np.testing.assert_allclose(
        records[0]["matched_given_word"], records[1]["matched_given_word"], atol=1e-15
    )
    return {
        "archive_sha256": fingerprint,
        "owner": owner,
        "recorded_sector_word": w,
        "held_control_probabilities": records,
        "clock_comparison_words": [
            laws[int(not same_class), int(eq == 1)].tolist()
            for same_class, eq in zip(bench.MATCH, bench.PAIR[w], strict=True)
        ],
    }


def acquire():
    bench = controller.source_bench()
    sys.path.insert(0, str(controller.SOURCE))
    try:
        reads = import_module("readouts")
    finally:
        sys.path.remove(str(controller.SOURCE))
    veto = controller.observed_flags(bench)
    common = min(float(np.min(1 + a * bench.BASIS[:, 0])) for a in ARMS) - 1 / 1024
    for a in ARMS:
        kept = source_law(bench, a)[1]
        assert abs(veto.sum() + bench.ORDINARY_GATE.mean() - 1) < 1e-13
        k = matching(bench, a, common)
        np.testing.assert_allclose(
            (kept * k[:, None]).sum(axis=1),
            bench.ORDINARY_GATE.mean() / 2 * common * bench.P0,
            atol=1e-16,
        )
    routes, _, _ = bench.signs()
    stations = {}
    for seed in SEEDS:
        wr, rr, cr = (
            np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(3)
        )
        meter = controller.calibrate(
            cr, sqrt(controller.FAMILY_LOG / (2 * controller.CALIBRATION))
        )
        banks = {
            a: word_meter(
                wr, source_law(bench, a), matching(bench, a, common), veto, bench
            )
            for a in ARMS
        }
        scales = controller.ranges(bench, rr, [bench.RHO, 0], routes, reads)
        ordinary = {
            a: controller.ranges(bench, rr, v["ordinary_word_moments"], routes, reads)
            for a, v in banks.items()
        }
        matched = {
            a: controller.ranges(bench, rr, v["matched_word_moments"], routes, reads)
            for a, v in banks.items()
        }
        v_unmatched = volume_ranges(
            ordinary,
            scales,
            {a: v["original_kept_count"] for a, v in banks.items()},
            routes,
            reads,
        )
        v_matched = volume_ranges(
            matched,
            scales,
            {a: v["word_matching_count"] for a, v in banks.items()},
            routes,
            reads,
        )
        contrasts = {}
        for a in controller.STRAINS:
            raw = [
                controller.difference(p, q)
                for p, q in zip(v_unmatched[a], v_unmatched[-a], strict=True)
            ]
            common_vol = [
                controller.difference(p, q)
                for p, q in zip(v_matched[a], v_matched[-a], strict=True)
            ]
            assert raw[0][0] > 0 > raw[1][1]
            assert all(x[0] <= 0 <= x[1] for x in common_vol)
            contrasts[a] = {
                "ordinary_chart_volume_contrasts": raw,
                **compare((banks[a], banks[-a]), common_vol, meter),
            }
        stations[str(seed)] = {
            "calibration": scales,
            "work_meter": meter,
            "banks": banks,
            "unmatched_stopped_counts": ordinary,
            "matched_stopped_counts": matched,
            "contrasts": contrasts,
        }
    return {
        "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "original_source_sha256": sha256(bench.RAW.read_bytes()).hexdigest(),
        "source_flag_control_sha256": sha256(
            controller.RECEIPT.read_bytes()
        ).hexdigest(),
        "common_matching_factor": common,
        "starts": STARTS,
        "sign_order": OUTCOMES,
        "word_count_axes": [
            "original_refused",
            "retained_matching_refused",
            "retained_matching_admitted",
        ],
        "level202_fixed_word_control": center_control(bench),
        "stations": stations,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    payload = json.dumps(acquire(), separators=(",", ":"), allow_nan=False).encode()
    if opts.write:
        RECEIPT.write_bytes(gzip.compress(payload, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != payload:
        raise ValueError("Word-matched work receipt differs from its replay")
    print("Verified four held populations, both renewal clocks and the work contrasts.")


if __name__ == "__main__":
    main()
