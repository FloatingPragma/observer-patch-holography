"""Use only public signs to physically route a coherent one-mark output."""

import argparse
import gzip
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path

import numpy as np

from ...row_24.current_coincidence.measure import bank
from ..advance_history_reconstruction.measure import FAMILY, difference, limits
from ..advance_meter_order.measure import material_from_archive
from ..coherent_probe_exit import measure as prior
from ..current_probe_tradeoff import measure as source
from ..neutral_helicity_order import measure as helicity
from ..terminal_impulse_daughter import measure as impulse

HERE = Path(__file__).resolve().parent
HELD, FACE, SIGNS = prior.HELD, prior.FACE, prior.SIGNS
TOL = 2e-12
SEEDS = (116107, 116117)
CAL = 2**24
ARMS = ("aligned", "opposite", "transparent", "copied_middle", "copied_final", "parked")
SIGN_WORDS = tuple(product(SIGNS, repeat=3))
COMMANDS = {
    arm: np.array([False if arm == "transparent" else (s*e*y > 0 if arm == "opposite" else s*e*y < 0)
                   for s, e, y in SIGN_WORDS]).reshape(2, 2, 2)
    for arm in ARMS
}


def sign_turn(wave, sign, turns):
    return prior.pulse(prior.pulse(prior.project(wave, sign), 0, turns[sign]), 1, turns[sign])


def inverse_turn(wave, sign, turns):
    inverse = turns[sign].conj().T
    return prior.pulse(prior.pulse(wave, 0, inverse), 1, inverse)


def exchange(wave, turns):
    branches = [inverse_turn(sign_turn(wave, sign, turns), sign, turns) for sign in SIGNS]
    transferred = branches[0] - branches[1]
    np.testing.assert_allclose(transferred, wave.swapaxes(0, 1), atol=TOL, rtol=0)
    return transferred


def earlier_wave(initial, first, middle, index, turns, components, arm):
    retained = sign_turn(initial, first, turns)
    if arm == "copied_middle":
        drive = components[index]
        spare = components[0]
    elif arm == "parked":
        drive = (FACE.law.SECTORS[0] + middle * FACE.law.SECTORS[1]) / np.sqrt(2)
        spare = FACE.law.SECTORS[0]
    else:
        drive = (components[0] + middle * components[1]) / np.sqrt(2)
        spare = components[0]
    return prior.pulse(prior.pulse(retained, 1, drive), 2, spare)


def instrument(daughter, turns, components, arm):
    upstream_arm = "coherent" if arm in ("aligned", "opposite", "transparent") else arm
    earlier = prior.instrument(daughter, turns, components, upstream_arm)
    expected = np.where(COMMANDS[arm][..., None], earlier[..., [1, 0, 2]], earlier)
    initial = np.einsum("i,j,k->ijk", daughter, prior.CLEAR, prior.SPARE)
    rows = np.zeros((2, 2, 2, 3))
    for i, first in enumerate(SIGNS):
        for j, middle in enumerate(SIGNS):
            wave = earlier_wave(initial, first, middle, j, turns, components, arm)
            native = [sign_turn(wave, sign, turns) for sign in SIGNS]
            if arm != "copied_final":
                plus, minus = (inverse_turn(n, sign, turns) for n, sign in zip(native, SIGNS, strict=True))
                native = [(plus + 1j*y*minus) / np.sqrt(2) for y in SIGNS]
            for k, outgoing in enumerate(native):
                if COMMANDS[arm][i, j, k]:
                    outgoing = exchange(outgoing, turns)
                rows[i, j, k] = prior.terminal(outgoing)
    np.testing.assert_allclose(rows, expected, atol=TOL, rtol=0)
    return rows


def reference_rotors(standards, initial_site):
    """Calibrate momentum readouts against either physically prepared reference mark."""
    initial = np.eye(3, dtype=int)[initial_site]
    probabilities = []
    for terminal in np.eye(3, dtype=int):
        local = [readouts[change + 1] for readouts, change in zip(standards, terminal - initial, strict=True)]
        amplitude = np.einsum("a,b,c->abc", *local).ravel()
        probabilities.append(np.square(abs(amplitude)))
    return np.array(probabilities)


def actuator_calibration(turns, standards, rng):
    tagged = np.pad((np.eye(3)[0] + 1j*np.eye(3)[1]) / np.sqrt(2), (3, 0))
    banks = []
    maximum_error = 0.
    for source_site in (0, 1):
        rotor = reference_rotors(standards, source_site)
        # Calibrate actual impulses relative to the known starting placement.
        for enabled in (False, True):
            if source_site == 0:
                initial = np.einsum("i,j,k->ijk", tagged, prior.CLEAR, prior.SPARE)
            else:
                initial = np.einsum("i,j,k->ijk", prior.CLEAR, tagged, prior.SPARE)
            outgoing = exchange(initial, turns) if enabled else initial
            target = 1-source_site if enabled else source_site
            terminal = prior.terminal(outgoing)
            np.testing.assert_allclose(terminal, np.eye(3)[target], atol=TOL, rtol=0)
            expected_ray = initial.swapaxes(0, 1) if enabled else initial
            np.testing.assert_allclose(outgoing, expected_ray, atol=TOL, rtol=0)
            # Calibrated Fourier shifts use the reference mark at the starting port.
            counts = bank(rng, terminal @ rotor, CAL)
            direction = (1 if source_site == 0 else -1) if enabled else 0
            impulse_index = impulse.READINGS.index((-3*direction, 3*direction, 0))
            assert counts[impulse_index] == CAL
            maximum_error = max(maximum_error, float(1 - limits(CAL, CAL)[0]))
            banks.append({"site": source_site, "relay": enabled, "signed_impulse": counts.tolist()})
    return banks, maximum_error


def acquire(enrolled, law, rotor, rng):
    effects = law[..., None] * np.square(abs(rotor))
    tube = np.array([bank(rng, p, int(n)) for p, n in zip(effects, enrolled, strict=True)])
    counted = tube.sum(axis=(-1, -2, -3, -4, -5))
    assert np.array_equal(counted, enrolled)
    moved = tube[..., prior.FAR].sum(axis=-1)
    np.testing.assert_array_equal(moved, tube[..., 1, :].sum(axis=-1))
    unconditional = limits(moved.sum(axis=(1, 2, 3)), enrolled)
    exact = law[..., 1].sum(axis=(1, 2, 3))
    assert np.all(unconditional[..., 0] - TOL <= exact)
    assert np.all(exact <= unconditional[..., 1] + TOL)
    return tube, unconditional


def report(stations):
    min_gap = 1.
    raw_controls = 0.
    max_prediction_gap = 0.
    forecast_width = 0.
    min_relabel_gap = 1.
    collected = 0
    for station in stations:
        intervals = np.array(station["overlap_intervals_99"]).mean(axis=0)
        forecast = difference(np.full_like(intervals, .5), intervals / 2)
        for arms in station["results"].values():
            for arm, row in arms.items():
                bounds = np.array(row["all_signs_collection_interval_99"])
                target = forecast if arm == "aligned" else 1 - forecast[:, ::-1] if arm == "opposite" else np.full_like(bounds, .5)
                prior.overlap(bounds, target)
                collected += int(np.array(row["probe"])[..., prior.FAR].sum())
                for a, b in ((0, 1), (1, 2)):
                    gap = difference(bounds[a], bounds[b])
                    if arm in ("aligned", "opposite"):
                        lower = gap[0] if arm == "aligned" else -gap[1]
                        min_gap = min(min_gap, float(lower))
                    else:
                        assert gap[0] <= 0 <= gap[1]
                        raw_controls = max(raw_controls, float(abs(gap).max()))
                if arm == "aligned":
                    forecast_width = max(forecast_width, float(np.max(target[:, 1] - target[:, 0])))
                    max_prediction_gap = max(max_prediction_gap, float(abs(bounds.mean(axis=1) - target.mean(axis=1)).max()))
            no_act = arms["transparent"]
            data = np.array(no_act["probe"]).sum(axis=-1)
            would_collect = np.where(COMMANDS["aligned"], data[..., 0], data[..., 1]).sum(axis=(1, 2, 3))
            denominators = data.sum(axis=(1, 2, 3, 4))
            relabeled = limits(would_collect, denominators)
            prior.overlap(relabeled, forecast)
            for a, b in ((0, 1), (1, 2)):
                min_relabel_gap = min(min_relabel_gap, float(difference(relabeled[a], relabeled[b])[0]))
            no_act["observer_only_relabel_interval_99"] = relabeled.tolist()
    assert min_gap > 0
    assert min_relabel_gap > 0
    return {"physical_all_signs_adjacent_gap_lower_99": min_gap,
            "unactuated_and_copy_control_gap_upper_99": raw_controls,
            "observer_only_relabel_gap_lower_99": min_relabel_gap,
            "independent_forecast_width_upper_99": forecast_width,
            "largest_forecast_midpoint_difference": max_prediction_gap,
            "recorded_collections": collected}


def run():
    archive = (HELD.HERE / "sources.json.gz").read_bytes()
    levels = json.loads(gzip.decompress(archive))["levels"]
    (neutral, _), (charged, _) = FACE.references()[0]
    basis = charged[3:]
    face_turns = {(i, sign): sum(FACE.law.seam_kraus(tuple(FACE.PORTS[port] for port in pair),
                                                   math.sqrt(2) if sign < 0 else 0))
                  for i, pair in enumerate(FACE.PAIRS) for sign in SIGNS}
    components = FACE.law.seam_kraus(prior.MID, math.sqrt(2))
    turns = source.final_turns()
    laws = {arm: np.array([instrument(ray, turns, components, arm) for ray in charged.T])
            for arm in ARMS}
    for arm, law in laws.items():
        total = law[..., 1].sum(axis=(1, 2, 3))
        if arm not in ("aligned", "opposite"):
            np.testing.assert_allclose(total, .5, atol=TOL, rtol=0)
    np.testing.assert_allclose((laws["aligned"] + laws["opposite"])[..., 1].sum(axis=(1, 2, 3)),
                               1, atol=TOL, rtol=0)
    standards = impulse.local_standards()[1]
    rotor = impulse.rotor_product(standards)
    neutral_sources = {}
    face_laws = {}
    for mode, index in helicity.MODES.items():
        neutral_sources[mode] = helicity.source_law(neutral, mode)
        stocks = (charged[:, 1], neutral[:, index], neutral[:, 1])
        face_laws[mode] = impulse.joint_law(stocks, basis, face_turns, "coherent", rotor)
    np.testing.assert_allclose(neutral_sources["upper"], HELD.actual_source("emitted")[3], atol=TOL, rtol=0)
    records = {}
    for level, windows in levels.items():
        material = material_from_archive(windows, level)
        stations = []
        for seed in SEEDS:
            prep, read, cal, actuator = map(np.random.default_rng,
                                            np.random.SeedSequence([seed, int(level)]).spawn(4))
            calibration, forecast = prior.standards(turns, sum(components), basis, cal)
            act_checks, act_error = actuator_calibration(turns, standards, actuator)
            observations = {}
            for mode, index in helicity.MODES.items():
                arms = {}
                for arm in ARMS:
                    upstream, enrolled = source.face_cohort(material, basis, neutral_sources[mode], index,
                                                            face_laws[mode], prep, read)
                    tape, intervals = acquire(enrolled, laws[arm], rotor, read)
                    arms[arm] = {"held_face": upstream, "probe": tape.tolist(),
                                 "all_signs_collection_interval_99": intervals.tolist()}
                observations[mode] = arms
            stations.append({"seed": seed, "calibration": calibration,
                             "actuator": act_checks, "actuator_error_upper_99": act_error,
                             "overlap_intervals_99": forecast.tolist(), "results": observations})
        records[level] = stations
    assert len(levels) * len(SEEDS) * (12 + 3 * len(helicity.MODES) * (len(ARMS) + 1)) <= FAMILY
    return {"donor_excerpt_sha256": sha256(archive).hexdigest(),
            "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "ports": prior.PORTS, "pointer_signs": SIGNS, "impulse_bins": impulse.READINGS,
            "controller_commands": {arm: matrix.astype(int).tolist() for arm, matrix in COMMANDS.items()},
            "family": FAMILY, "levels": records,
            "summary": report([station for stations in records.values() for station in stations])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    data = HELD.encoded(result)
    location = HERE / "records.json.gz"
    if args.write:
        with location.open("xb") as archive:
            archive.write(gzip.compress(data, mtime=0))
    elif gzip.decompress(location.read_bytes()) != data:
        raise SystemExit("Feed-forward charged probe records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
