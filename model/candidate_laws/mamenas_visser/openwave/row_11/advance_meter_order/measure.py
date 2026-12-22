"""Resolve intermediate material-advance and charged daughter records on the held face."""

import argparse
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

from ...row_24.current_coincidence.measure import bank
from ..neutral_helicity_order import measure as prior

HERE = Path(__file__).resolve().parent
HELD, FACE = prior.HELD, prior.FACE
TOL = 2e-12
FAMILY = 2**16
SEEDS = (113711, 113719)
CALIBRATION_SHOTS = 2**28
GAINS = {"coin": 0., "partial": .6, "sharp": 1.}
INDICATIONS = (1, -1)


def contact(wave, pair, turn, sign):
    return FACE.turn((wave + sign * wave.swapaxes(*pair)) / 2, pair, turn)


def split_advance(wave):
    arrived = np.zeros_like(wave)
    FACE.locate(arrived, 2)[:] = FACE.locate(wave, 2)
    return wave - arrived, arrived


def pointer(gain, indication):
    return math.sqrt((1 - indication * gain) / 2), math.sqrt((1 + indication * gain) / 2)


def instrument(stock, basis, turns, gain):
    """Calculate one outcome array with sign, indication and terminal axes."""
    initial = np.einsum("a,b,c->abc", *stock)
    records = []
    for signs in FACE.WORDS:
        wave = initial
        for tick, sign in enumerate(signs[:2]):
            wave = contact(wave, FACE.PAIRS[tick], turns[tick, sign], sign)
        early, arrived = split_advance(wave)
        row = []
        for indication in INDICATIONS:
            a, b = pointer(gain, indication)
            output = contact(a * early + b * arrived, FACE.PAIRS[2],
                             turns[2, signs[2]], signs[2])
            row.append(HELD.record((output,), basis))
        records.append(row)
    law = np.array(records)
    np.testing.assert_allclose(law[..., 9:], 0, atol=TOL, rtol=0)
    np.testing.assert_allclose(law.sum(), 1, atol=TOL, rtol=0)
    return law


def radius(starts):
    return np.sqrt(np.log(2 * FAMILY / .01) / (2 * starts)) + TOL


def calibrate(gain, rng):
    # Each independent calibration starts with a known sector at the marked port.
    probabilities = np.array([pointer(gain, indication) for indication in INDICATIONS]).T**2
    counts = np.array([bank(rng, p, CALIBRATION_SHOTS) for p in probabilities])
    rates = counts[:, 0] / CALIBRATION_SHOTS
    np.testing.assert_allclose(probabilities.sum(axis=-1), 1, atol=TOL, rtol=0)
    assert np.all(abs(rates - probabilities[:, 0]) < radius(CALIBRATION_SHOTS))
    centre = rates[1] - rates[0]
    error = 2 * radius(CALIBRATION_SHOTS)
    return {"known_clear_then_marked": counts.tolist(),
            "gain_interval_99": [centre - error, centre + error]}


def material_from_archive(windows, level):
    material = []
    for window in windows:
        for cell in window["donors"]:
            port, _, stocks = FACE.recovered(cell)
            material.append(([level, cell["cell"], port], stocks[0]))
    return material


def arm_results(tape, hits, admitted):
    joint = hits / admitted[:, None, None, None]
    terminal = hits[..., 6:9].sum(axis=(1, 2))
    witness = hits[1, prior.ORDER_WORD, :, 6:9]
    counts = witness.sum(axis=-1)
    assert counts.min() > 0
    return {"tape": tape, "joint_frequencies": joint.tolist(),
            "order": prior.comparison(terminal / admitted[:, None], radius(admitted)),
            "joint_witness_per_admitted": float(witness[:, 0].sum() / admitted[1]),
            "joint_witness_radius_99": float(radius(admitted[1])),
            "daughter_given_indication_and_arrival": (witness[:, 0] / counts).tolist(),
            "daughter_given_indication_radius_99": radius(counts).tolist()}


def difference(left, right, value, error):
    delta = np.array(left[value]) - np.array(right[value])
    bound = np.array(left[error]) + np.array(right[error])
    return np.stack((delta - bound, delta + bound), axis=-1)


def magnitude(interval):
    left, right = interval
    return (0 if left <= 0 <= right else min(abs(left), abs(right)), max(abs(left), abs(right)))


def summarize(stations, exact_visibility):
    summary = {}
    for setting in GAINS:
        gain = []
        visibility = []
        conditional = []
        orders = []
        for station in stations:
            row = station["meters"][setting]
            gain.append(row["calibration"]["gain_interval_99"])
            upper, lower = row["emitted_or_control"].values()
            zero_upper, zero_lower = station["meters"]["coin"]["emitted_or_control"].values()
            witness_args = ("joint_witness_per_admitted", "joint_witness_radius_99")
            base_low, base_high = magnitude(difference(zero_upper, zero_lower, *witness_args))
            assert base_low > 0
            low, high = magnitude(difference(upper, lower, *witness_args))
            visibility.append((low / base_high, high / base_low))
            bounds = difference(upper, lower, "daughter_given_indication_and_arrival",
                                "daughter_given_indication_radius_99")
            conditional.append([magnitude(row) for row in bounds])
            orders.append([upper["order"]["rankings"], lower["order"]["rankings"]])
        summary[setting] = {
            "gain_union_99": [min(a for a, _ in gain), max(b for _, b in gain)],
            "calculated_visibility": exact_visibility[setting],
            "visibility_union_99": [min(a for a, _ in visibility), max(b for _, b in visibility)],
            "conditional_daughter_gap_magnitude_union_99": [
                [min(row[i][0] for row in conditional), max(row[i][1] for row in conditional)]
                for i in range(len(INDICATIONS))],
            "low_to_high_rankings_by_station": orders,
        }
    assert summary["partial"]["gain_union_99"][0] > 0
    assert summary["partial"]["visibility_union_99"][0] > 0
    assert all(row[0] > 0 for row in summary["partial"]["conditional_daughter_gap_magnitude_union_99"])
    for setting in ("coin", "partial"):
        assert all(row == [[(0, 1, 2)], [(2, 1, 0)]]
                   for row in summary[setting]["low_to_high_rankings_by_station"])
    assert all(len(set_ranks) == 6 for row in summary["sharp"]["low_to_high_rankings_by_station"]
               for set_ranks in row)
    for setting in GAINS:
        lo, hi = summary[setting]["visibility_union_99"]
        assert lo <= exact_visibility[setting] <= hi
    return summary


def run():
    raw = (HELD.HERE / "sources.json.gz").read_bytes()
    donors = json.loads(gzip.decompress(raw))["levels"]
    (neutral, _), (charged, _) = FACE.references()[0]
    basis = charged[3:]
    turns = {(tick, sign): sum(FACE.law.seam_kraus(tuple(FACE.PORTS[port] for port in pair),
                                                 math.sqrt(2) if sign < 0 else 0))
             for tick, pair in enumerate(FACE.PAIRS) for sign in FACE.SIGNS}
    sources = {label: prior.source_law(neutral, label) for label in prior.MODES}
    np.testing.assert_allclose(sources["upper"], HELD.actual_source("emitted")[3], atol=TOL, rtol=0)
    baseline = prior.face_effects(neutral, basis, turns)
    prior.check_conjugation(neutral, basis, turns, baseline)
    effects = {}
    visibilities = {}
    for setting, gain in GAINS.items():
        effects[setting] = {}
        visibilities[setting] = visibility = math.sqrt(1 - gain**2)
        for mode, index in prior.MODES.items():
            parents = [(np.pad(ray, (3, 0)), neutral[:, index], neutral[:, 1]) for ray in basis.T]
            effect = np.array([instrument(stock, basis, turns, gain) for stock in parents])
            coherent = baseline[mode, "coherent"]["joint"]
            flagged = baseline[mode, "flag_before_final"]["joint"]
            np.testing.assert_allclose(effect.sum(axis=2), visibility * coherent + (1 - visibility) * flagged,
                                       atol=TOL, rtol=0)
            effects[setting][mode] = effect
        # Fix the axial parent, all signed records and the same terminal location.
        up, low = (table[1, prior.ORDER_WORD, :, 6:9] for table in effects[setting].values())
        np.testing.assert_allclose(up.sum(axis=-1), low.sum(axis=-1), atol=TOL, rtol=0)
    levels = {}
    for level, windows in donors.items():
        material = material_from_archive(windows, level)
        stations = []
        for seed in SEEDS:
            parent_rng, read_rng, cal_rng = map(np.random.default_rng,
                                                np.random.SeedSequence([seed, int(level)]).spawn(3))
            meters = {}
            for setting, gain in GAINS.items():
                observations = {}
                for mode, index in prior.MODES.items():
                    effect = effects[setting][mode]
                    tape, hits, admitted = prior.observe(material, basis, parent_rng, read_rng,
                                                          sources[mode], effect, index)
                    assert np.all(abs(hits / admitted[:, None, None, None] - effect / 2)
                                  < radius(admitted)[:, None, None, None])
                    observations[mode] = arm_results(tape, hits, admitted)
                meters[setting] = {"calibration": calibrate(gain, cal_rng),
                                   "emitted_or_control": observations}
            stations.append({"seed": seed, "meters": meters})
        levels[level] = stations
    assert len(levels) * len(SEEDS) * len(GAINS) * (len(prior.MODES) * 3 * (8 * 2 * 14 + 7) + 2) <= FAMILY
    return {"usb_excerpt_sha256": sha256(raw).hexdigest(),
            "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "levels": levels, "ports": FACE.PORTS, "contact_words": FACE.WORDS,
            "witness_word": FACE.WORDS[prior.ORDER_WORD], "indications": INDICATIONS,
            "family": FAMILY, "calibration_shots": CALIBRATION_SHOTS,
            "summary": summarize([station for stations in levels.values() for station in stations],
                                 visibilities)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    raw = HELD.encoded(result)
    path = HERE / "records.json.gz"
    if args.write:
        with path.open("xb") as archive:
            archive.write(gzip.compress(raw, mtime=0))
    elif gzip.decompress(path.read_bytes()) != raw:
        raise SystemExit("Advance-meter records differ")
    for setting, row in result["summary"].items():
        print(setting, row["gain_union_99"], row["visibility_union_99"],
              row["conditional_daughter_gap_magnitude_union_99"])


if __name__ == "__main__":
    main()
