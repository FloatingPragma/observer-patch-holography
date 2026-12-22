"""Infer route and interference records from two separately calibrated advance meters."""

import argparse
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta

from ...row_24.current_coincidence.measure import bank
from ..advance_meter_order import measure as meter
from ..neutral_helicity_order import measure as helicity

HERE = Path(__file__).resolve().parent
HELD, FACE = helicity.HELD, helicity.FACE
GAINS = {"first": 3 / 5, "second": 12 / 13, "held": 4 / 5, "sharp": 1.}
SEEDS = (114107, 114113)
CAL_SHOTS = 2**28
FAMILY = 2**18
TOL = 2e-12
NEGATIVE = (0, helicity.ORDER_WORD, 2)
AXIAL = (1, helicity.ORDER_WORD, 6)


def limits(hits, total):
    """Two-sided Clopper–Pearson limits, including rare and empty outcomes."""
    tail = .01 / (2 * FAMILY)
    lower = np.where(hits == 0, 0, beta.ppf(tail, hits, total - hits + 1))
    upper = np.where(hits == total, 1, beta.isf(tail, hits + 1, total - hits))
    interval = np.stack((lower, upper), axis=-1)
    assert np.isfinite(interval).all()
    return interval


def difference(a, b):
    return a - b[..., ::-1]


def multiply(a, b):
    endpoints = a[..., :, None] * b[..., None, :]
    return np.stack((endpoints.min(axis=(-2, -1)), endpoints.max(axis=(-2, -1))), axis=-1)


def divide(a, b):
    assert np.all(b[..., 0] > 0)
    return multiply(a, 1 / b[..., ::-1])


def overlap(a, b):
    result = np.stack((np.maximum(a[..., 0], b[..., 0]), np.minimum(a[..., 1], b[..., 1])), axis=-1)
    assert np.all(result[..., 0] <= result[..., 1] + TOL)
    return result


def contains(bounds, values):
    assert np.all(bounds[..., 0] - TOL <= values)
    assert np.all(values <= bounds[..., 1] + TOL)


def calibrate(gain, rng):
    probabilities = np.array([meter.pointer(gain, sign) for sign in meter.INDICATIONS]).T**2
    counts = np.array([bank(rng, row, CAL_SHOTS) for row in probabilities])
    intervals = limits(counts[:, 0], CAL_SHOTS)
    contains(intervals, probabilities[:, 0])
    interval = difference(intervals[1], intervals[0]).clip(0, 1)
    return counts.tolist(), interval


def indications(law):
    return law[:, :, 0], law[:, :, 1]


def reconstruct(first, second, gain_first, gain_second):
    plus, minus = indications(first)
    plus_second, minus_second = indications(second)
    first_sum = plus + minus
    second_sum = plus_second + minus_second
    first_visibility = np.sqrt(1 - gain_first[::-1]**2)
    second_visibility = np.sqrt(1 - gain_second[::-1]**2)
    contrast = divide(difference(first_sum, second_sum), difference(first_visibility, second_visibility))
    summed_routes = difference(second_sum, multiply(contrast, second_visibility))
    first_difference = divide(difference(plus, minus), gain_first)
    second_difference = divide(difference(plus_second, minus_second), gain_second)
    route_difference = overlap(first_difference, second_difference)
    return {"advanced": (summed_routes + route_difference) / 2,
            "unadvanced": difference(summed_routes, route_difference) / 2,
            "interference": contrast,
            "passive_unadvanced": difference(first_sum, first_difference) / 2}


def predict(route, gain):
    advanced, unadvanced, contrast = (route[key] for key in ("advanced", "unadvanced", "interference"))
    visibility = np.sqrt(1 - gain[::-1]**2)
    high_weight = (1 + gain) / 2
    low_weight = (1 - gain[::-1]) / 2
    cross = multiply(contrast, visibility) / 2
    plus = multiply(advanced, high_weight) + multiply(unadvanced, low_weight) + cross
    minus = multiply(advanced, low_weight) + multiply(unadvanced, high_weight) + cross
    return np.stack((plus, minus), axis=2)


def freeze_laws(neutral, basis, turns):
    return {
        name: {
            mode: np.array([meter.instrument((np.pad(ray, (3, 0)), neutral[:, index], neutral[:, 1]),
                                             basis, turns, gain) for ray in basis.T])
            for mode, index in helicity.MODES.items()
        }
        for name, gain in GAINS.items()
    }


def run():
    raw = (HELD.HERE / "sources.json.gz").read_bytes()
    archive = json.loads(gzip.decompress(raw))["levels"]
    (neutral, _), (charged, _) = FACE.references()[0]
    basis = charged[3:]
    turns = {(tick, sign): sum(FACE.law.seam_kraus(tuple(FACE.PORTS[port] for port in pair),
                                                 math.sqrt(2) if sign < 0 else 0))
             for tick, pair in enumerate(FACE.PAIRS) for sign in FACE.SIGNS}
    sources = {mode: helicity.source_law(neutral, mode) for mode in helicity.MODES}
    np.testing.assert_allclose(sources["upper"], HELD.actual_source("emitted")[3], atol=TOL, rtol=0)
    effects = freeze_laws(neutral, basis, turns)
    np.testing.assert_allclose(effects["sharp"]["upper"], effects["sharp"]["lower"], atol=TOL, rtol=0)
    terminal = effects["sharp"]["upper"][NEGATIVE[:2]][1, NEGATIVE[2]] / 2
    assert terminal > 0
    specs = {}
    negative_bounds = []
    sharp_bounds = []
    axial_effect_bounds = []
    max_prediction_width = 0.
    for level, windows in archive.items():
        material = meter.material_from_archive(windows, level)
        stations = []
        for seed in SEEDS:
            prep, read, calibration = map(np.random.default_rng,
                                          np.random.SeedSequence([seed, int(level)]).spawn(3))
            cal = {}
            gains = {}
            for name, gain in GAINS.items():
                counts, gains[name] = calibrate(gain, calibration)
                cal[name] = {"clear_then_marked": counts, "gain_interval_99": gains[name].tolist()}
            tapes = {}
            transfers = {}
            contrasts = {}
            for mode, index in helicity.MODES.items():
                banks = {}
                observations = {}
                for name, laws in effects.items():
                    tape, hits, admitted = helicity.observe(material, basis, prep, read,
                                                            sources[mode], laws[mode], index)
                    total = admitted[:, None, None, None]
                    bounds = limits(hits, total)
                    contains(bounds, laws[mode] / 2)
                    observations[name] = bounds
                    banks[name] = tape
                route = reconstruct(observations["first"], observations["second"],
                                    gains["first"], gains["second"])
                sharp_plus, sharp_minus = indications(observations["sharp"])
                overlap(route["advanced"], sharp_plus)
                overlap(route["unadvanced"], sharp_minus)
                held = predict(route, gains["held"])
                overlap(held, observations["held"])
                contains(held, effects["held"][mode] / 2)
                max_prediction_width = max(max_prediction_width, float(np.max(held[..., 1] - held[..., 0])))
                contrasts[mode] = route["interference"][AXIAL]
                if mode == "upper":
                    negative_bounds.append(route["passive_unadvanced"][NEGATIVE].tolist())
                    sharp_bounds.append(sharp_minus[NEGATIVE].tolist())
                transfers[mode] = {
                    "reconstructed": {key: value.tolist() for key, value in route.items()},
                    "held_prediction": held.tolist(),
                    "held_observed_99": observations["held"].tolist(),
                    "sharp_observed_99": observations["sharp"].tolist(),
                }
                tapes[mode] = banks
            overlap(*(np.array(transfers[mode]["sharp_observed_99"]) for mode in helicity.MODES))
            axial_effect_bounds.append(difference(contrasts["upper"], contrasts["lower"]).tolist())
            stations.append({"seed": seed, "calibrations": cal, "raw": tapes, "analysis": transfers})
        specs[level] = stations
    assert len(SEEDS) * len(specs) * len(GAINS) * (len(helicity.MODES) * 3 * 8 * 2 * 14 + 2) <= FAMILY
    assert max(hi for _, hi in negative_bounds) < 0
    assert min(lo for lo, _ in sharp_bounds) > 0
    assert min(lo for lo, _ in axial_effect_bounds) > 0
    return {
        "usb_excerpt_sha256": sha256(raw).hexdigest(),
        "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "contact_words": FACE.WORDS,
        "candidate_ports": FACE.PORTS,
        "negative_witness_bin": NEGATIVE,
        "axial_witness_bin": AXIAL,
        "family": FAMILY,
        "calibration_shots": CAL_SHOTS,
        "levels": specs,
        "summary": {
            "passive_unadvanced_union_99": [min(lo for lo, _ in negative_bounds), max(hi for _, hi in negative_bounds)],
            "sharp_unadvanced_union_99": [min(lo for lo, _ in sharp_bounds), max(hi for _, hi in sharp_bounds)],
            "axial_interference_excess_union_99": [min(lo for lo, _ in axial_effect_bounds), max(hi for _, hi in axial_effect_bounds)],
            "maximum_held_prediction_width_99": max_prediction_width,
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    data = HELD.encoded(result)
    path = HERE / "records.json.gz"
    if args.write:
        with path.open("xb") as archive:
            archive.write(gzip.compress(data, mtime=0))
    elif gzip.decompress(path.read_bytes()) != data:
        raise SystemExit("Advance-history reconstruction records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
