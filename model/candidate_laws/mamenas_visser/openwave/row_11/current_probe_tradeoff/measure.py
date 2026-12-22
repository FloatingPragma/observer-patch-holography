"""Read a phase-reference probe's response and charge transfer on the held daughter."""

import argparse
import gzip
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path

import numpy as np

from ...row_24.current_coincidence.measure import bank
from ..advance_history_reconstruction.measure import FAMILY, difference, limits
from ..advance_meter_order.measure import material_from_archive
from ..neutral_helicity_order import measure as prior
from ..terminal_impulse_daughter import measure as impulse

HERE = Path(__file__).resolve().parent
HELD, FACE = prior.HELD, prior.FACE
EDGE = (0, 7)
DRAWS = 2**28
CAL_SHOTS = 2**24
SEEDS = (115313, 115321)
TOL = 2e-12
EARLY_WORD = prior.ORDER_WORD
POSES = (
    ("blank", 0., "plus", False),
    ("marked", 1., "plus", False),
    ("mixed_plus", .5, "plus", False),
    ("mixed_minus", .5, "minus", False),
    ("mixed_real", .5, "real", False),
    ("coherent_plus", .5, "plus", True),
)


def marked_anchors():
    first, second, _ = np.eye(3)
    return {name: np.pad((first + phase * second) / np.sqrt(2), (3, 0))
            for name, phase in (("plus", 1j), ("minus", -1j), ("real", 1))}


def final_turns():
    return {sign: sum(FACE.law.seam_kraus(EDGE, math.sqrt(2) if sign < 0 else 0))
            for sign in FACE.SIGNS}


def probe_outcomes(wave, turns):
    """Consume the actual last two registers and read each sector after the turn."""
    rows = []
    for sign in FACE.SIGNS:
        compared = (wave + sign * wave.swapaxes(-2, -1)) / 2
        outgoing = np.einsum("xi,...ij,yj->...xy", turns[sign], compared, turns[sign])
        rows.append([[np.square(abs(outgoing[..., a, b])).sum() for b in FACE.SECTORS]
                     for a in FACE.SECTORS])
    return np.array(rows)


def probe_components(setting, anchors):
    _, marked, axis, coherent = setting
    blank_ray = np.eye(6)[2]
    marked_ray = anchors[axis]
    if coherent:
        ray = math.sqrt(1 - marked) * blank_ray + np.exp(1j * np.pi / 3) * math.sqrt(marked) * marked_ray
        return ((1., ray),)
    return ((1 - marked, blank_ray), (marked, marked_ray))


def law_for(daughter, setting, anchors, turns):
    calculated = sum(weight * probe_outcomes(np.outer(daughter, ray), turns)
                     for weight, ray in probe_components(setting, anchors))
    np.testing.assert_allclose(calculated.sum(), 1, atol=TOL, rtol=0)
    _, marked, axis, _ = setting
    predicted = np.zeros_like(calculated)
    predicted[:, 0, 1] = predicted[:, 1, 0] = (1 - marked) / 4
    minus = (1 - abs(np.vdot(daughter, anchors[axis]))**2) / 2
    predicted[:, 1, 1] = marked * np.array([1 - minus, minus])
    np.testing.assert_allclose(calculated, predicted, atol=TOL, rtol=0)
    return calculated


def verify_fraction(stock, turns, basis, probe_laws, anchors, direct):
    # Project the actual accepted face waves onto terminal site and daughter.
    waves = impulse.precedents(stock, FACE.WORDS[EARLY_WORD], turns, "coherent")
    probes = final_turns()
    for label, daughter in enumerate(basis.T):
        prepared = np.pad(daughter, (3, 0))
        for setting in POSES:
            name = setting[0]
            probe = sum(weight * probe_outcomes(np.einsum("...i,j->...ij", wave, reference), probes)
                        for weight, reference in probe_components(setting, anchors)
                        for wave in (
                            np.einsum("ab,i->abi", FACE.locate(branch, 2) @ daughter.conj(), prepared)
                            for branch in waves))
            np.testing.assert_allclose(probe, direct[label] * probe_laws[name][label],
                                       atol=TOL, rtol=0)


def calibration(rng, anchors, turns):
    standards = [*np.eye(6)[3:], anchors["plus"], anchors["minus"]]
    compare = []
    expectation = (.25, .25, .5, 0., .5)
    for stock, expected in zip(standards, expectation, strict=True):
        law = probe_outcomes(np.outer(stock, anchors["plus"]), turns)
        np.testing.assert_allclose(law[1, 1, 1], expected, atol=TOL, rtol=0)
        measured = bank(rng, law, CAL_SHOTS)
        lo, hi = limits(measured[1, 1, 1], CAL_SHOTS)
        assert lo - TOL <= expected <= hi + TOL
        compare.append(measured.tolist())
    counts = {}
    for pose in POSES:
        name, nominal, _, _ = pose
        weight = sum(w * np.square(abs(ray[3:])).sum() for w, ray in probe_components(pose, anchors))
        actual = bank(rng, [1 - weight, weight], CAL_SHOTS)
        lo, hi = limits(actual[1], CAL_SHOTS)
        assert lo - TOL <= nominal <= hi + TOL
        counts[name] = {"sector_counts": actual.tolist(), "marked_interval_99": [lo, hi]}
    return {"geometric_probe_records": compare, "probe_sectors": counts}


def face_cohort(material, basis, source, mode, laws, prep, read):
    records = []
    admitted = 0
    for label, stock in material:
        tape = bank(prep, abs(basis.conj().T @ stock[3:])**2, DRAWS)
        admitted += int(tape[1])
        records.append({"donor": label, "requested_axial_parent": tape.tolist()})
    neutrals = bank(read, source, admitted)
    face = np.array([bank(read, laws, int(n)) for n in neutrals[:, 1, mode]])
    assert face.sum() == neutrals[:, 1, mode].sum()
    transfer = impulse.READINGS.index((-3, 0, 3))
    routed = face[:, EARLY_WORD, transfer, 6:9].sum(axis=0)
    return {"parent": records, "parent_admitted": admitted,
            "neutral": neutrals.tolist(), "face": face.tolist()}, routed


def confidence(probes):
    total = probes.sum(axis=(1, 2, 3))
    same = probes[:, :, 1, 1].sum(axis=1)
    return {
        "complete": limits(probes, total[:, None, None, None]).tolist(),
        "minus_given_both_marked": (limits(probes[:, 1, 1, 1], same).tolist() if same.min() > 0 else None),
        "transfer_by_sign": limits(probes[:, :, 0, 1], total[:, None]).tolist(),
    }


def report(stations):
    lower_same_sector = 1.
    upper_transfer = 0.
    upper_real_pair = 0.
    maximum_phase_mixture_gap = 0.
    transferred = 0
    for station in stations:
        for mode in prior.MODES:
            arms = station["observations"][mode]
            for name in ("mixed_plus", "mixed_minus", "coherent_plus"):
                conditional = np.array(arms[name]["bounds"]["minus_given_both_marked"])
                if name == "mixed_minus":
                    conditional = conditional[::-1]
                gaps = difference(conditional[:-1], conditional[1:])
                lower_same_sector = min(lower_same_sector, float(gaps[:, 0].min()))
            real = np.array(arms["mixed_real"]["bounds"]["minus_given_both_marked"])
            gap = difference(real[0], real[2])
            assert gap[0] <= 0 <= gap[1]
            upper_real_pair = max(upper_real_pair, float(abs(gap).max()))
            for name, pose in arms.items():
                measured = np.array(pose["bounds"]["transfer_by_sign"])
                nominal = (1 - next(p[1] for p in POSES if p[0] == name)) / 4
                marked = np.array(station["calibration"]["probe_sectors"][name]["marked_interval_99"])
                forecast = (1 - marked[::-1]) / 4
                assert np.all(measured[..., 0] <= forecast[1]) and np.all(forecast[0] <= measured[..., 1])
                assert np.all(measured[..., 0] - TOL <= nominal) and np.all(nominal <= measured[..., 1] + TOL)
                for i, j in combinations(range(3), 2):
                    pair = difference(measured[i], measured[j])
                    assert np.all(pair[..., 0] <= 0) and np.all(pair[..., 1] >= 0)
                    upper_transfer = max(upper_transfer, float(abs(pair).max()))
                transferred += int(np.array(pose["probe_counts"])[:, :, 0, 1].sum())
            coherent = np.array(arms["coherent_plus"]["bounds"]["complete"])
            mixed = np.array(arms["mixed_plus"]["bounds"]["complete"])
            residual = difference(coherent, mixed)
            assert np.all(residual[..., 0] <= 0) and np.all(residual[..., 1] >= 0)
            maximum_phase_mixture_gap = max(maximum_phase_mixture_gap, float(abs(residual).max()))
    assert lower_same_sector > 0
    return {
        "same_sector_min_adjacent_gap_lower_99": lower_same_sector,
        "transferred_same_sign_max_label_gap_upper_99": upper_transfer,
        "real_reference_conjugate_gap_upper_99": upper_real_pair,
        "coherent_mixture_max_bin_difference_upper_99": maximum_phase_mixture_gap,
        "recorded_mark_transfers_at_probe": transferred,
    }


def run():
    archive = (HELD.HERE / "sources.json.gz").read_bytes()
    levels = json.loads(gzip.decompress(archive))["levels"]
    (neutral, _), (charged, _) = FACE.references()[0]
    basis = charged[3:]
    turns = {(i, sign): sum(FACE.law.seam_kraus(tuple(FACE.PORTS[p] for p in pair),
                                              math.sqrt(2) if sign < 0 else 0))
             for i, pair in enumerate(FACE.PAIRS) for sign in FACE.SIGNS}
    anchors = marked_anchors()
    native_probe = final_turns()
    effects = {pose[0]: np.array([law_for(ray, pose, anchors, native_probe) for ray in charged.T])
               for pose in POSES}
    np.testing.assert_allclose(effects["mixed_plus"], effects["coherent_plus"], atol=TOL, rtol=0)
    rotor = impulse.rotor_product(impulse.local_standards()[1])
    sources = {}
    face = {}
    for mode, index in prior.MODES.items():
        stocks = (charged[:, 1], neutral[:, index], neutral[:, 1])
        sources[mode] = prior.source_law(neutral, mode)
        face[mode] = impulse.joint_law(stocks, basis, turns, "coherent", rotor)
        far = impulse.READINGS.index((-3, 0, 3))
        verify_fraction(stocks, turns, basis, effects, anchors, face[mode][EARLY_WORD, far, 6:9])
    np.testing.assert_allclose(sources["upper"], HELD.actual_source("emitted")[3], atol=TOL, rtol=0)
    records = {}
    for level, windows in levels.items():
        material = material_from_archive(windows, level)
        stations = []
        for seed in SEEDS:
            prep, read, reference = map(np.random.default_rng,
                                        np.random.SeedSequence([seed, int(level)]).spawn(3))
            standards = calibration(reference, anchors, native_probe)
            observations = {}
            for mode, index in prior.MODES.items():
                arms = {}
                for pose in POSES:
                    name = pose[0]
                    first, daughter_counts = face_cohort(material, basis, sources[mode], index,
                                                         face[mode], prep, read)
                    counts = np.array([bank(read, law, int(n))
                                       for law, n in zip(effects[name], daughter_counts, strict=True)])
                    assert np.array_equal(counts.sum(axis=(1, 2, 3)), daughter_counts)
                    measured = confidence(counts)
                    intervals = np.array(measured["complete"])
                    assert np.all(intervals[..., 0] - TOL <= effects[name])
                    assert np.all(effects[name] <= intervals[..., 1] + TOL)
                    arms[name] = {"face_tape": first, "probe_counts": counts.tolist(), "bounds": measured}
                observations[mode] = arms
            stations.append({"seed": seed, "calibration": standards, "observations": observations})
        records[level] = stations
    assert len(levels) * len(SEEDS) * (5 + len(POSES) * (1 + len(prior.MODES) * 3 * 11)) <= FAMILY
    return {
        "usb_excerpt_sha256": sha256(archive).hexdigest(),
        "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "face_contact_words": FACE.WORDS,
        "admitted_face_word": FACE.WORDS[EARLY_WORD],
        "face_rotor_shifts": impulse.READINGS,
        "probe_seam": EDGE,
        "probe_signs": FACE.SIGNS,
        "calibration_shots": CAL_SHOTS,
        "preparation_shots": DRAWS,
        "family": FAMILY,
        "levels": records,
        "summary": report([station for stations in records.values() for station in stations]),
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
        raise SystemExit("Charge and phase-reference probe records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
