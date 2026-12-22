"""Count held level-202 recoil records on finite native contact paths."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from math import pi
from pathlib import Path
from time import perf_counter

import numpy as np

from ....clock_readout import angle_read, histogram, signed_error
from ...seam_search.measure import orientation
from ..lepton_search import measure as held
from ..lepton_search.composed_clock import phase_calibration
from ....row_24.current_coincidence.coherent_arrival import turn


HERE = Path(__file__).resolve().parent
SEEDS = (411271, 411287)
KICKS = np.array([-pi / 4, 0, pi / 4, -pi / 5, pi / 5])
PAIRS = ((0, 1), (1, 2), (0, 1), (1, 2))
SIGNS = tuple(product((1, -1), repeat=len(PAIRS)))
ARMS = ("active", "parked", "address_copied")
SHOTS = 2**23
FAMILY = 2**25
ERROR = signed_error(SHOTS, FAMILY) / 2
TOL = 2e-12
READERS = {"address": (2, 4), "address_and_line": 2, "retained_sign_and_address": 4}
CONTRASTS = {
    "even": (.5, -1., .5, 0., 0.),
    "odd": (-1., 0., 1., 0., 0.),
    "held_even": (0., -1., 0., .5, .5),
    "held_odd": (0., 0., 0., -1., 1.),
}


def booked(pair, masks):
    if orientation(*pair) == "antipodal":
        return None
    counts = np.bincount(np.minimum(held.POPCOUNT[masks], 4), minlength=5)
    return (*pair, int(np.argmax(counts[1:])) + 1) if counts[1:].sum() else None


def routes(top, core, index, arrays):
    words, banks = arrays["words"], arrays["sign_banks"]
    skipped = Counter()
    selected = []
    owners = core[np.bitwise_count(words) == 1]
    for source in owners:
        port = int(words[index[source]]).bit_length() - 1
        slots = np.flatnonzero(top.ports[source] == port)
        if not len(slots):
            skipped["no_marked_gateway"] += 1
            continue
        slot = int(slots[0])
        other, back, geometry = held.gateway(top, source, slot)
        if index[other] < 0 or int(words[index[other]]) >> back & 1:
            skipped["no_clear_core_reciprocal"] += 1
            continue
        reverse = int(top.reverse_slots[source, slot])
        np.testing.assert_array_equal(
            banks[:, index[source], 30 + slot], banks[:, index[other], 30 + reverse]
        )
        gate = booked(geometry, banks[:, index[source], 30 + slot])
        if gate is None:
            skipped["no_active_gateway_geometry"] += 1
            continue
        for seam, pair in enumerate(held.law.LABELLING):
            if back not in pair:
                continue
            last = next(p for p in pair if p != back)
            if int(words[index[other]]) >> last & 1:
                continue
            internal = booked(pair, banks[:, index[other], seam])
            if internal is not None:
                selected.append(((source, port, other, back, last), (gate, internal)))
                break
        else:
            skipped["no_active_clear_internal_receiver"] += 1
    assert len(owners) == len(selected) + sum(skipped.values())
    return selected, skipped


def contact(wave, pair, sign, matrix):
    sites = tuple(p + wave.ndim - 3 for p in pair)
    projected = (wave + sign * wave.swapaxes(*sites)) / 2
    return turn(projected, sites, matrix) if sign < 0 else projected


def local_lines(wave, readers):
    banks = []
    for p, reader in enumerate(readers):
        # Shape is cohorts, parent line, then the three stock axes.
        address = [slice(None)] * 5
        for q in range(3):
            address[2 + q] = slice(3, 6) if q == p else slice(0, 3)
        mark = np.moveaxis(wave[tuple(address)], 2 + p, 2).reshape(
            len(KICKS), 3, 3, 9
        )
        read = np.einsum("lm,kpmn->kpln", reader[3:, 3:].conj().T, mark)
        banks.append(np.sum(abs(read) ** 2, axis=-1))
    return np.stack(banks, axis=2)


def plate(number):
    return np.exp(1j * number * KICKS)


def reference(rng):
    rows = []
    for z in plate(1):
        banks = {
            axis: histogram(rng, [(1 + part) / 2, (1 - part) / 2], SHOTS)
            for axis, part in (("X", z.real), ("Y", z.imag))
        }
        interval = angle_read(banks, FAMILY)
        assert interval[0] <= np.angle(z) <= interval[1]
        rows.append({"counts": banks, "phase_99": interval})
    return rows


def terminal_waves(readers, drives, arm, *, stop=len(PAIRS)):
    """Keep the coherent stock and every sign until the terminal analyzer."""
    if not 1 <= stop <= len(PAIRS):
        raise ValueError("Stop must follow one of the four booked contacts")
    initial = np.einsum(
        "ai,b,c->iabc", readers[0][:, 3:], readers[1][:, 0], readers[2][:, 0]
    )[None, ...]
    turns = (drives * 2) if arm != "parked" else (np.eye(6),) * 4
    phases = np.zeros((len(KICKS), 1, 6, 6, 6), dtype=complex)
    for position in range(3):
        address = [slice(None), 0] + [slice(0, 3)] * 3
        address[2 + position] = slice(3, 6)
        phases[tuple(address)] = plate(position)[:, None, None, None]
    first = {}
    for sign in (1, -1):
        launch = contact(initial, PAIRS[0], sign, turns[0])
        if arm == "address_copied":
            separated = []
            for position in (0, 1):
                picked = np.zeros_like(launch)
                address = [slice(None)] * 2 + [slice(0, 3)] * 3
                address[2 + position] = slice(3, 6)
                picked[tuple(address)] = launch[tuple(address)]
                separated.append(phases * picked)
            first[sign] = separated
        else:
            first[sign] = (phases * launch,)
    for first_sign, *rest in product((1, -1), repeat=stop):
        terminal = []
        for launched in first[first_sign]:
            wave = launched
            for pair, sign, matrix in zip(PAIRS[1:stop], rest, turns[1:stop], strict=True):
                wave = contact(wave, pair, sign, matrix)
            terminal.append(wave)
        yield tuple(terminal)


def bank(readers, drives, arm):
    records = [sum(local_lines(wave, readers) for wave in terminal)
               for terminal in terminal_waves(readers, drives, arm)]
    counted = np.stack(records, axis=2)
    np.testing.assert_allclose(counted.sum(axis=(2, 3, 4)), 1, atol=TOL, rtol=0)
    return counted


def arrival_components(wave):
    """Pack B and C arrivals in order of mark, clear A, and other clear stock."""
    at_b = np.moveaxis(wave[..., :3, 3:, :3], -2, -3)
    at_c = np.moveaxis(wave[..., :3, :3, 3:], -1, -3)
    return at_b, at_c


def path_crosscheck(readers, drives, expected):
    """Independently expand each actual active sign word over its swap histories."""
    start = (readers[0][:, 3:], readers[1][:, 0], readers[2][:, 0])
    for index, word in enumerate(SIGNS):
        wave = np.zeros((len(KICKS), 3, 6, 6, 6), complex)
        for swaps in product((False, True), repeat=len(PAIRS)):
            ports = list(start)
            mark = 0
            weight = 1 / 16
            for tick, ((a, b), sign, swap) in enumerate(zip(PAIRS, word, swaps, strict=True)):
                if swap:
                    ports[a], ports[b] = ports[b], ports[a]
                    weight *= sign
                    if mark in (a, b):
                        mark = a + b - mark
                if sign < 0:
                    for p in (a, b):
                        ports[p] = drives[tick % 2] @ ports[p]
                if tick == 0:
                    phases = plate(mark)
            factors = [tensor if p == mark else tensor[:, None] for p, tensor in enumerate(ports)]
            stock = np.einsum("ap,bp,cp->pabc", *factors)
            wave += weight * phases[:, None, None, None, None] * stock
        np.testing.assert_allclose(local_lines(wave, readers), expected[:, :, index],
                                   atol=TOL, rtol=0)


def visits(rng, probabilities, admission):
    """Keep every preparation refusal alongside counts by word, address and line."""
    counts = np.empty_like(probabilities, dtype=np.int64)
    refuses = []
    for i, kick in enumerate(probabilities):
        rejected = []
        for p, table in enumerate(kick):
            draws = histogram(rng, np.r_[1 - admission[p], admission[p] * table.ravel()], SHOTS)
            counts[i, p] = np.reshape(draws["draws"][1:], table.shape)
            rejected.append(draws["draws"][0])
        refuses.append(rejected)
    return counts, refuses


def archived_paths(record, topology):
    """Verify the pilot archive and prepare the mass-blind path enrollment."""
    top = held.Topology.load(topology)
    owners = top.owners
    with record.open("rb") as stream:
        archive = held.RecordArchive(stream)
        arrays = {name: archive.map_array(name) for name in archive.layouts}
        for name, values in arrays.items():
            assert sha256(memoryview(values).cast("B")).hexdigest() == archive.metadata["records_sha256"][name]
        core = np.flatnonzero(top.distance <= archive.metadata["radius"])
        assert len(core) == archive.owner_count
        assert top.digest() == archive.metadata["topology_digest"]
        assert all(owners[node] == int.from_bytes(label, "big")
                   for node, label in zip(core, arrays["owner_bytes"], strict=True))
        index = np.full(len(top.distance), -1, int)
        index[core] = np.arange(len(core))
        selected, skipped = routes(top, core, index, arrays)
        prepared = [
            ([[str(owners[source]), port], [str(owners[other]), back],
              [str(owners[other]), last]], cases,
             held.donor(top, index, arrays, source, port))
            for (source, port, other, back, last), cases in selected
        ]
        source = {"records_sha256": held.digest(record), "topology_sha256": held.digest(topology),
                  "owners": archive.owner_count, "sweeps": archive.sweeps}
    return source, prepared, skipped


def protocol(record, topology):
    source, selected, skipped = archived_paths(record, topology)
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    phase_refs = [reference(rng) for rng in rngs]
    measurements = []
    exact_address_residual = 0.
    max_phase_radius = max(
        (reading["phase_99"][1] - reading["phase_99"][0]) / 2
        for lab in phase_refs for reading in lab
    )
    for path, cases, marked in selected:
        drives = tuple(held.sim.rotation(*case) for case in cases)
        local_words = (drives[0], drives[0], drives[1])
        calibrations = [phase_calibration(local_words, rng) for rng in rngs]
        readers = calibrations[0][0]
        admission = abs(readers[0][:, 3:].conj().T @ marked) ** 2
        probabilities = {arm: bank(readers, drives, arm) for arm in ARMS}
        if not measurements:
            path_crosscheck(readers, drives, probabilities["active"])
        for arm, p in probabilities.items():
            position = p.sum(axis=(2, 4))
            reference_position = np.broadcast_to(position[1], position.shape)
            exact_address_residual = max(
                exact_address_residual, float(np.max(abs(position - reference_position)))
            )
            np.testing.assert_allclose(position, reference_position, atol=TOL, rtol=0)
            if arm == "address_copied":
                np.testing.assert_allclose(p, np.broadcast_to(p[1], p.shape), atol=TOL, rtol=0)
        labs = []
        for rng, (_, _, clocks) in zip(rngs, calibrations, strict=True):
            for clock in clocks:
                lower, upper = angle_read(clock["banks"], FAMILY)
                clock["interval_99"] = [-upper, -lower]
            read = {"clocks": clocks, "arms": {}}
            for arm, probability in probabilities.items():
                counts, refuses = visits(rng, probability, admission)
                assert np.all(counts.sum(axis=(2, 3, 4)) + np.asarray(refuses) == SHOTS)
                read["arms"][arm] = {"counts": counts.tolist(), "refusals": refuses}
            labs.append(read)
        measurements.append({
            "path": path,
            "drive_cases": cases,
            "labs": labs,
        })
    # The family counts every reported coarse event, not just the largest effects.
    comparisons = len(measurements) * len(SEEDS) * (
        len(ARMS) * len(KICKS) * 3 * (3 + 9 + 16 * 3) + 12
    ) + len(KICKS) * 2 * len(SEEDS)
    assert measurements and comparisons < FAMILY
    return {
        "source": source,
        "seeds": SEEDS, "kicks": KICKS.tolist(), "shots_per_setting": SHOTS, "family": FAMILY,
        "count_axes": ["kick", "heralded_line", "sign_word", "mark_address", "terminal_line"],
        "sign_order": SIGNS,
        "references": phase_refs, "measurements": measurements,
        "summary": {
            "paths": len(measurements), "excluded_singletons": dict(skipped),
            "count_coordinates": comparisons,
            "plate_angle_radius_99": max_phase_radius,
            "pooled_address_max_numerical_difference": exact_address_residual,
            "comparisons_by_arm": summarize(measurements),
        },
    }


def summarize(measurements):
    result = {}
    for arm in ARMS:
        counted = np.asarray([[lab["arms"][arm]["counts"] for lab in instance["labs"]]
                              for instance in measurements])
        summary = {}
        for name, axis in READERS.items():
            tests = {}
            axes = tuple(a + 2 for a in axis) if isinstance(axis, tuple) else axis + 2
            banks = counted.sum(axis=axes).reshape(len(measurements), len(SEEDS), len(KICKS), 3, -1)
            for effect, weights in CONTRASTS.items():
                estimates = np.einsum("ijklm,k->ijlm", banks, weights) / SHOTS
                # Both stations must resolve the same bin and the same direction.
                left, right = estimates.transpose(1, 0, 2, 3)
                aligned = np.sign(left) == np.sign(right)
                common = np.where(aligned, np.minimum(abs(left), abs(right)), 0.)
                lower = np.maximum(common - 2 * ERROR, 0.)
                if name == "address" or arm == "address_copied":
                    assert np.max(abs(estimates)) <= 2 * ERROR
                tests[effect] = {
                    "path_line_pairs_resolved_by_both": int(np.any(lower > 0, axis=-1).sum()),
                    "max_joint_lower_99": float(lower.max()),
                    "max_upper_99": float(np.max(abs(estimates)) + 2 * ERROR),
                }
            summary[name] = tests
        result[arm] = summary
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    before = perf_counter()
    result = protocol(args.records, args.topology)
    payload = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    path = HERE / "records.json.gz"
    if args.write:
        path.write_bytes(gzip.compress(payload, mtime=0))
    elif gzip.decompress(path.read_bytes()) != payload:
        raise SystemExit("Level-202 recoil records differ")
    print(json.dumps(result["summary"] | {"wall_seconds": perf_counter() - before}, indent=2))


if __name__ == "__main__":
    main()
