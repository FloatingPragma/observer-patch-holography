"""Read a chronological two-contact clock and test its cold daughter budget."""

import argparse
import json
from math import pi
from pathlib import Path

import numpy as np

from . import measure as held


SEEDS = (406921, 406927)
SHOTS = 2**22
PHASE_SHOTS = 2**32
TOL = 3e-12
SITES = tuple(index for index in np.ndindex(6, 6, 6) if sum(x >= 3 for x in index) == 1)
COORDINATES = tuple(np.array(SITES).T)
RULERS = {"aligned_ground": 0, "signed_phase_origin": -1}


def reference_words(drive_cases, *, reverse=False):
    gateway, seam = (held.sim.rotation(*case) for case in drive_cases)
    return (gateway, gateway @ seam if reverse else seam @ gateway, seam)


def phase_calibration(words, rng):
    readers, intervals, reported = [], np.zeros((3, 2, 2)), []
    for site, word in enumerate(words):
        rays = np.zeros((6, 6), complex)
        for sector in (0, 1):
            use = slice(3 * sector, 3 * sector + 3)
            values, vectors = np.linalg.eig(word[use, use])
            phase = -np.angle(values)
            order = np.argsort(phase)
            g = float(phase[order[-1]])
            np.testing.assert_allclose(phase[order], [-g, 0, g], rtol=0, atol=TOL)
            rays[use, use] = vectors[:, order]
            low, middle = rays[:, use].T[:2]
            prepared = word @ (low + middle) / np.sqrt(2)
            banks = {
                axis: held.histogram(
                    rng,
                    [
                        float(np.vdot(prepared, effect @ prepared).real)
                        for effect in held.analyzers(low, middle, axis)
                    ],
                    PHASE_SHOTS,
                )
                for axis in ("X", "Y")
            }
            start, stop = held.angle_read(banks, 256)
            assert -stop < g < -start
            intervals[site, sector] = (-stop, -start)
            reported.append(
                {
                    "site": site,
                    "sector": sector,
                    "gap": g,
                    "interval_99": [-stop, -start],
                    "banks": banks,
                }
            )
        np.testing.assert_allclose(rays.conj().T @ rays, np.eye(6), rtol=0, atol=TOL)
        readers.append(rays)
    assert sum(np.max(intervals[:, :, 1], axis=1)) < pi
    return readers, intervals, reported


def retained(drives, parked):
    matrices = []
    for signs in held.SIGNS:
        columns = []
        for source in SITES:
            wave = np.zeros((6, 6, 6), complex)
            wave[source] = 1
            for pair, setting, sign in zip(held.PAIRS, drives, signs, strict=True):
                rotation = setting if sign < 0 and not parked else np.eye(6)
                wave = held.turn(
                    (wave + sign * wave.swapaxes(*pair)) / 2, pair, rotation
                )
            read = wave[COORDINATES]
            np.testing.assert_allclose(
                np.vdot(read, read), np.vdot(wave, wave), rtol=0, atol=TOL
            )
            columns.append(read)
        matrices.append(np.column_stack(columns))
    np.testing.assert_allclose(
        sum(step.conj().T @ step for step in matrices),
        np.eye(len(SITES)),
        rtol=0,
        atol=TOL,
    )
    return matrices


def interval(coefficients, intervals):
    lo = np.where(coefficients >= 0, intervals[:, :, 0], intervals[:, :, 1])
    hi = np.where(coefficients >= 0, intervals[:, :, 1], intervals[:, :, 0])
    return float(np.sum(lo * coefficients)), float(np.sum(hi * coefficients))


def eligible(parent, shift, intervals):
    cases = {}
    for row, modes in enumerate(SITES):
        location = next(site for site, line in enumerate(modes) if line >= 3)
        clear = [site for site in range(3) if site != location]
        if location == 0 or any(modes[site] == 0 for site in clear):
            continue
        charge = np.zeros((3, 2), dtype=int)
        charge[0, 1], charge[location, 1] = (
            parent + shift,
            -(modes[location] - 3 + shift),
        )
        _, ceiling = interval(charge, intervals)
        if ceiling <= 0:
            continue
        observed_work = -charge
        for site in (1, 2):
            observed_work[site, 0] -= shift
        for site in clear:
            observed_work[site, 0] += modes[site] + shift
        work = interval(observed_work, intervals)
        assert work[0] > 0
        cases[row] = work
    return cases


def observer(readers, intervals, marked, arm_matrices, rng):
    basis = np.kron(np.kron(readers[0], readers[1]), readers[2])
    packed = np.ravel_multi_index(COORDINATES, (6, 6, 6))
    basis = basis[np.ix_(packed, packed)]
    arm_matrices = {
        name: [basis.conj().T @ step @ basis for step in steps]
        for name, steps in arm_matrices.items()
    }
    admission = abs(readers[0][:, 3:].conj().T @ marked) ** 2
    summary = {
        name: {
            key: {"calibrated_options": 0, "counts": 0, "lowest_work_99": 100.0}
            for key in RULERS
        }
        for name in arm_matrices
    }
    counts = {}
    for parent in range(3):
        start = SITES.index((parent + 3, 0, 0))
        for name, steps in arm_matrices.items():
            probs = abs(np.array([step[:, start] for step in steps])) ** 2
            draws = held.histogram(
                rng,
                np.r_[1 - admission[parent], admission[parent] * probs.ravel()],
                SHOTS,
            )["draws"]
            visits = np.array(draws[1:]).reshape(probs.shape)
            if name == "commanded_word":
                assert not np.delete(visits, start, axis=1).any()
            counts[f"{name}_{parent}"] = {
                "refusals": draws[0],
                "joint_counts": visits.tolist(),
            }
            for key, shift in RULERS.items():
                options = eligible(parent, shift, intervals)
                target = summary[name][key]
                target["calibrated_options"] += len(options)
                target["counts"] += int(visits[:, list(options)].sum())
                if options:
                    target["lowest_work_99"] = min(
                        target["lowest_work_99"],
                        min(bounds[0] for bounds in options.values()),
                    )
    return {"counts": counts, "summary": summary}


def replay_donor(record, topology, sealed):
    for field, path in (("record_sha256", record), ("topology_sha256", topology)):
        if held.digest(path) != sealed["source"][field]:
            raise ValueError(
                "Source differs from the sealed heterogeneous clock experiment"
            )
    top = held.Topology.load(topology)
    source, port = sealed["observed_path"]["sites"][0]
    row = top.owners.index(int(source))
    with record.open("rb") as stream:
        archive = held.RecordArchive(stream)
        core = np.flatnonzero(top.distance <= archive.metadata["radius"])
        index = np.full(len(top.distance), -1, int)
        index[core] = np.arange(len(core))
        arrays = {
            name: archive.map_array(name)
            for name in ("sign_banks", "click_words", "words")
        }
        assert arrays["words"][index[row]] == 1 << port
        return held.donor(top, index, arrays, row, port)


def run(record, topology):
    prior = held.HERE / "records.json"
    sealed = json.loads(prior.read_bytes())
    marked = replay_donor(record, topology, sealed)
    cases = sealed["observed_path"]["drive_cases"]
    words = reference_words(cases)
    reverse = reference_words(cases, reverse=True)
    for normal, swapped in zip(words, reverse, strict=True):
        a, b = (
            np.sort(-np.angle(np.linalg.eigvals(matrix)))
            for matrix in (normal, swapped)
        )
        np.testing.assert_allclose(a, b, rtol=0, atol=TOL)
    drives = (words[0], words[2])
    active = retained(drives, False)
    full = np.kron(np.kron(words[0], words[1]), words[2])
    packed = np.ravel_multi_index(COORDINATES, (6, 6, 6))
    commanded = full[np.ix_(packed, packed)]
    # Check the actual turns on a coherent one-mark carrier standard.
    reference = np.zeros((6, 6, 6))
    reference[COORDINATES] = np.arange(1, len(SITES) + 1) / np.linalg.norm(
        np.arange(1, len(SITES) + 1)
    )
    replay = held.turn(
        held.turn(reference, held.PAIRS[0], drives[0]), held.PAIRS[1], drives[1]
    )
    np.testing.assert_allclose(
        replay[COORDINATES], commanded @ reference[COORDINATES], rtol=0, atol=TOL
    )
    arms = {
        "retained_active": active,
        "retained_parked": retained(drives, True),
        "commanded_word": [commanded],
    }
    repeat_check = []
    for signs, step in zip(held.SIGNS, active, strict=True):
        eigen = np.linalg.eigvals(step)
        survivor = (
            np.linalg.svd(np.linalg.matrix_power(step, 16), compute_uv=False)[0] ** 2
        )
        repeat_check.append(
            {
                "signs": signs,
                "spectral_radius": float(max(abs(eigen))),
                "maximum_16_repeated_admission_probability": float(survivor),
            }
        )
    assert (
        max(
            row["maximum_16_repeated_admission_probability"] for row in repeat_check[1:]
        )
        < 1
    )
    labs = []
    for seed in SEEDS:
        phase_rng, count_rng = (
            np.random.default_rng(n) for n in np.random.SeedSequence(seed).spawn(2)
        )
        readers, intervals, readings = phase_calibration(words, phase_rng)
        labs.append(
            {
                "phase_readings": readings,
                "terminal": observer(readers, intervals, marked, arms, count_rng),
            }
        )
    return {
        "source": sealed["source"],
        "sealed_path_sha256": held.digest(prior),
        "path": sealed["observed_path"]["sites"],
        "drive_cases": cases,
        "retained_sign_order": held.SIGNS,
        "terminal_line_order": SITES,
        "seeds": SEEDS,
        "phase_shots": PHASE_SHOTS,
        "terminal_shots_per_apply": SHOTS,
        "reversed_word_middle_matrix_distance": float(
            np.linalg.norm(words[1] - reverse[1])
        ),
        "retained_sign_repetition": repeat_check,
        "labs": labs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    replay = run(args.records, args.topology)
    text = json.dumps(replay, indent=2, allow_nan=False) + "\n"
    target = held.HERE / "composed_clock.json"
    if args.write:
        target.write_text(text)
    elif json.loads(target.read_text()) != json.loads(text):
        raise SystemExit("Two-contact composed clock records differ")
    print(
        json.dumps(
            {
                "terminal": [lab["terminal"]["summary"] for lab in replay["labs"]],
                "repeat": replay["retained_sign_repetition"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
