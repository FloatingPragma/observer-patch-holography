"""Read phase and matched clock energy on a retained 10M optical arrival."""

import argparse
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation.reference import operators
from .....row_09.__main__ import frame
from .....row_29.emission_reception.measure import TOL, act, branch, clock, native_law, sample
from .. import photon_routes_held as held
from .. import photon_routes_replay as replay
from ..closed_return.__main__ import ARCHIVE, enroll
from ..vertex_or_transient.__main__ import verify


OUT = Path(__file__).with_name("receipt.json.gz")
SEEDS = (390221, 390229)
ARMS = ("joint", "emission_axis_copied", "separate_gateway", "parked_collector", "cold")


def candidate_routes(topology):
    frames = law.port_vectors()
    opposite = np.argmax(np.all(frames[0][:, None] == -frames[0][None, :], axis=2), axis=1)
    for frame_axes in frames:
        np.testing.assert_array_equal(frame_axes[opposite], -frame_axes)
    owners = topology["enrolled_owners"]
    seams = {frozenset(edge) for edge in law.LABELLING}
    enrolled = []
    for link, (a, b, _, _, p, q, live) in enumerate(topology["enrolled_links"]):
        if live:
            continue
        assert q == opposite[p]
        for source, pickup in enumerate(opposite.tolist()):
            sites = ((a, source), (a, p), (b, q), (b, pickup))
            if frozenset((source, p)) not in seams or frozenset((q, pickup)) not in seams:
                continue
            if all(not (owners[i]["sector_word"] >> port) & 1 for i, port in sites):
                enrolled.append((link, sites))
    assert len(enrolled) == 6
    return enrolled


def apparatus(sites):
    ports = [port for _, port in sites]
    contacts = list(zip(ports[:-1], ports[1:], strict=True))
    turns = [[sum(operators(p, q, bit)) for bit in (0, 1)] for p, q in contacts]
    np.testing.assert_allclose(turns[1], np.broadcast_to(np.eye(6), (2, 6, 6)), atol=TOL, rtol=0)
    np.testing.assert_allclose(turns[0][1], turns[2][1].conj().T, atol=TOL, rtol=0)
    modes = np.pad(frame(contacts[0], 0), ((0, 3), (0, 0)))
    diagonal = modes.conj().T @ turns[0][1] @ modes
    np.testing.assert_allclose(diagonal, np.diag(np.diag(diagonal)), atol=TOL, rtol=0)
    levels = -np.angle(np.diag(diagonal))
    order = np.argsort(levels)
    return modes[:, order], levels[order] - min(levels), turns


def energy_ledger(modes, levels, turns):
    """Check the clear-sector clock effect and the cold-arrival amplitude for each word."""
    ground, *upper = modes.T
    one = np.eye(3)
    swap = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    energy = np.diag(levels)
    pair_energy = np.kron(energy, one) + np.kron(one, energy)
    for contact in turns:
        for bit, turn in enumerate(contact):
            local = modes.conj().T @ turn @ modes
            np.testing.assert_allclose(turn @ modes, modes @ local, atol=TOL, rtol=0)
            np.testing.assert_allclose(local @ energy, energy @ local, atol=TOL, rtol=0)
            operator = np.kron(local, local) @ (np.eye(9) + (1 - 2*bit) * swap) / 2
            np.testing.assert_allclose(operator @ pair_energy, pair_energy @ operator, atol=TOL, rtol=0)

    ground_read = np.outer(ground, ground.conj())
    hot_read = modes[:, 1:] @ modes[:, 1:].conj().T
    for signs in product((0, 1), repeat=3):
        positive = np.empty((2, 2), dtype=complex)
        for column, source in enumerate(upper):
            material = np.einsum("a,b,c,d->abcd", source, ground, ground, ground)
            for site, (sign, contact) in enumerate(zip(signs, turns, strict=True)):
                material = branch(material, site, sign, contact[sign])
                if site == 0:
                    material = act(act(material, ground_read, 0), hot_read, 1)
            for row, pickup in enumerate(upper):
                positive[row, column] = np.einsum("abcd,a,b,c,d->", material, ground.conj(),
                                                 ground.conj(), ground.conj(), pickup.conj())
        # This verifies the full accepted two-line map, including its phase.
        analyzer = (modes[:, 1:].conj().T @ turns[2][signs[2]] @ turns[0][signs[0]]
                    @ modes[:, 1:])
        calibrated = analyzer.conj().T @ positive
        np.testing.assert_allclose(calibrated.conj().T @ calibrated, np.eye(2)/64, atol=TOL, rtol=0)
        np.testing.assert_allclose(calibrated, np.eye(2) * calibrated[0, 0], atol=TOL, rtol=0)
        for rung in (np.diag([1, 0]), np.diag([0, 1])):
            np.testing.assert_allclose(calibrated.conj().T @ rung @ calibrated, rung/64, atol=TOL, rtol=0)


def read_laws(modes, turns):
    g, u, v = modes.T
    states = {
        "Z": (u, v),
        "X": ((u + v)/np.sqrt(2), (u - v)/np.sqrt(2)),
        "Y": ((u + 1j*v)/np.sqrt(2), (u - 1j*v)/np.sqrt(2)),
    }
    laws = []
    for arm in ARMS:
        for axis, basis in states.items():
            words = []
            for bit, source in enumerate(basis):
                launch = g if arm == "cold" else source
                refused, table = native_law(launch, basis, modes, turns, arm)
                words.append(table.sum(axis=3))
                admitted = table[..., 2:4]
                if arm == "joint":
                    np.testing.assert_allclose(admitted[..., bit], 1/64, atol=TOL, rtol=0)
                    np.testing.assert_allclose(admitted[..., 1-bit], 0, atol=TOL, rtol=0)
                elif arm == "emission_axis_copied":
                    expected = [int(bit == i)/64 for i in range(2)] if axis == "Z" else [1/128, 1/128]
                    np.testing.assert_allclose(admitted, np.broadcast_to(expected, admitted.shape),
                                               atol=TOL, rtol=0)
                else:
                    np.testing.assert_allclose(admitted, 0, atol=TOL, rtol=0)
                laws.append((arm, axis, bit, launch, refused, table))
            if arm == "joint":
                np.testing.assert_allclose(words[0], words[1], atol=TOL, rtol=0)
    return laws


def run():
    topology, source, *_ = enroll()
    design = json.loads(held.DESIGN.read_text())
    assert sha256(replay.SOURCE.read_bytes()).hexdigest() == design["source"]["archived_ranges_sha256"]
    starts = tuple(s-1 for s in design["held_parked_sweeps"])
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    enrollment = []
    counts = {arm: {axis: [0, 0] for axis in ("Z", "X", "Y")} for arm in ARMS}
    designs = []
    intervals = []
    for link, sites in candidate_routes(topology):
        modes, levels, turns = apparatus(sites)
        energy_ledger(modes, levels, turns)
        laws = read_laws(modes, turns)
        endpoints = [[topology["enrolled_owners"][i]["row"], p] for i, p in sites]
        clocks = [clock(rng, modes, turns) for rng in rngs]
        for bank in clocks:
            bounds = np.array([[reading["interval"] for reading in side] for side in bank])
            assert np.all(bounds[..., 0] < levels[1:]) and np.all(levels[1:] < bounds[..., 1])
            assert np.all(bounds[:, 0, 0] > 0) and np.all(bounds[:, 0, 1] < bounds[:, 1, 0])
            intervals.extend(bounds.tolist())
        enrollment.append({"sites": endpoints, "clear_clock_gaps": levels[1:].tolist(), "independent_clocks": clocks})
        designs.append((link, sites, modes[:, 0], laws))

    def book(**record):
        if record["lag"] != 0:
            return
        booking = {"record_sweep": record["start"], "routes": []}
        for link, sites, ground, laws in designs:
            word = int(record["native"][link])
            stocks = np.pad(np.array([record["native_material"][i, p] for i, p in sites]), ((0, 0), (0, 3)))
            rows = []
            for arm, axis, bit, launch, refusal, table in laws:
                prep = abs(np.einsum("ij,ij->i", np.array([launch, ground, ground, ground]).conj(), stocks))**2
                banks = [sample(rng, np.clip(prep, 0, 1), refusal, table) for rng in rngs]
                for bank in banks:
                    readings = np.asarray(bank["ordered_signs_and_outcomes"]).sum(axis=(0, 1, 2))
                    counts[arm][axis][0] += int(readings[2 + bit])
                    counts[arm][axis][1] += int(readings[3 - bit])
                rows.append({"arm": arm, "axis": axis, "launch": bit, "stations": banks})
            booking["routes"].append({"ordinary_gateway_byte": word, "readings": rows})
        bookings.append(booking)

    bookings = []
    checked = replay.run(starts, record_booking=book, topology=topology, source=source)
    assert len(bookings) == 16
    assert all(match > 0 and other == 0 for match, other in counts["joint"].values())
    assert all(not any(pair) for arm in ARMS[2:] for pair in counts[arm].values())
    span = np.array(intervals)
    return {
        "archive_source_sha256": sha256(replay.SOURCE.read_bytes()).hexdigest(),
        "archive_extension_sha256": sha256(ARCHIVE.read_bytes()).hexdigest(),
        "held_design_sha256": sha256(held.DESIGN.read_bytes()).hexdigest(),
        "checked_original_sign_bits": checked["original_distinct_comparison_bits_checked"],
        "checked_original_terminal_bits": checked["original_terminal_bits_checked"],
        "acquisition_settings": {"seeds": list(SEEDS), "routes": enrollment},
        "clock_interval_union_by_line": np.stack((span[..., 0].min(axis=0), span[..., 1].max(axis=0)), axis=1).tolist(),
        "total_arrival_probability_given_preparation": 1/8,
        "joint_arrival_and_word_probability_given_preparation": 1/64,
        "collected_matching_and_other": counts,
        "held_bookings": bookings,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        encoded = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
        OUT.write_bytes(gzip.compress(encoded, mtime=0))
    else:
        verify(json.loads(gzip.decompress(OUT.read_bytes())), result)
    print(result["collected_matching_and_other"])
