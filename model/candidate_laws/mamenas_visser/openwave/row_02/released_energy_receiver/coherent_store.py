"""Read a finite work store on the matched level-202 receiver."""

import argparse
from hashlib import sha256
import json
from itertools import product
from pathlib import Path

import numpy as np

from . import long_native_work as parent


RECEIPT = Path(__file__).with_name("coherent-store.json")
REGISTERED = parent.RECEIPT
ENERGY_LABELS = parent.TOTAL_LINE_WORDS[parent.TOTAL_LINE_INDEX]
OFFSET = tuple((2 * np.ptp(ENERGY_LABELS, axis=0)).tolist())
TOL = 2e-11
SEEDS = (230641, 230653)
ARMS = ("shared_store", "read_store_after_alignment", "store_omits_contact")


def spectral_frames(turns):
    frames = []
    for turn in (turns[0], turns[0], turns[1]):
        frame = np.zeros((6, 6), complex)
        for sector in (slice(0, 3), slice(3, 6)):
            values, vectors = np.linalg.eig(turn[sector, sector])
            frame[sector, sector] = vectors[:, np.argsort(-np.angle(values))]
        frames.append(frame)
    return frames


def step(branches, operation, metered):
    """Advance amplitudes by an energy difference on the two work ladders."""
    if not metered:
        return {key: operation @ wave for key, wave in branches.items()}
    labels = parent.TOTAL_LINE_WORDS
    indices = [np.flatnonzero(parent.TOTAL_LINE_INDEX == i) for i in range(len(labels))]
    excited = {}
    for key, wave in branches.items():
        # Compare only blocks occupied by the actual incoming wave.
        for start, start_rows in zip(labels, indices, strict=True):
            if np.max(abs(wave[start_rows])) < TOL:
                continue
            for finish, finish_rows in zip(labels, indices, strict=True):
                value = operation[np.ix_(finish_rows, start_rows)] @ wave[start_rows]
                if np.max(abs(value)) < TOL:
                    continue
                target = tuple((np.asarray(key) + start - finish).tolist())
                assert all(
                    0 <= count <= 2 * n for count, n in zip(target, OFFSET, strict=True)
                )
                excited.setdefault(target, np.zeros_like(wave))[finish_rows] += value
    return {key: wave for key, wave in excited.items() if np.max(abs(wave)) >= TOL}


def laws(frames, turns, arm):
    energy = parent.energy
    basis = energy.restrict(energy.tensor(frames))
    identity = np.eye(6)
    align = energy.restrict(
        energy.tensor((identity, frames[2] @ frames[1].conj().T, identity))
    )
    first, second = list(energy.booked_operations(turns))[:2]
    first_channels = first[1], first[3] @ first[2]
    second_channels = second[1], second[3] @ second[2]
    initial = np.eye(len(ENERGY_LABELS))[:, energy.STARTS]

    def in_basis(operation):
        return basis.conj().T @ operation @ basis

    routes, intermediate = {}, {}
    for i, initial_contact in enumerate(first_channels):
        start = in_basis(initial_contact) @ initial
        # The first contact preserves the calibrated dial on both signs.
        assert (
            np.max(
                abs(
                    start[
                        np.any(
                            ENERGY_LABELS[:, None] != ENERGY_LABELS[energy.STARTS],
                            axis=-1,
                        )
                    ]
                )
            )
            < TOL
        )
        forwarded = step({OFFSET: start}, in_basis(align), True)
        intermediate[i] = {
            key: np.sum(abs(value) ** 2, axis=0) for key, value in forwarded.items()
        }
        # A projective read of the battery keeps each recorded outcome separate.
        groups = (
            list(forwarded.items())
            if arm == "read_store_after_alignment"
            else [(None, forwarded)]
        )
        for middle, blocks in groups:
            if middle is not None:
                blocks = {middle: blocks}
            for j, contact in enumerate(second_channels):
                received = step(blocks, in_basis(contact), arm != "store_omits_contact")
                returned = step(received, in_basis(align.conj().T), True)
                for end, wave in returned.items():
                    routes[i, j, middle, end] = abs(wave.T) ** 2
    total = sum(row.sum(axis=1) for row in routes.values())
    np.testing.assert_allclose(total, 1, atol=TOL, rtol=0)
    if arm == "shared_store":
        for i, j in product(range(2), repeat=2):
            expected = (
                abs(
                    (
                        in_basis(
                            align.conj().T
                            @ second_channels[j]
                            @ align
                            @ first_channels[i]
                        )
                        @ initial
                    ).T
                )
                ** 2
            )
            measured = {
                end: row
                for (left, right, _, end), row in routes.items()
                if (left, right) == (i, j)
            }
            assert set(measured) == {OFFSET}
            np.testing.assert_allclose(measured[OFFSET], expected, atol=TOL, rtol=0)
    return routes, intermediate


def acquire(rng, branches, population):
    # The receipt retains the actual store output, the two signs and the
    # full terminal line reading, including starts where the mark stays home.
    keys, rows = zip(*branches.items(), strict=True)
    law = np.array(rows) * population[None, :, None]
    law = law.clip(0)
    counts = rng.multinomial(parent.SHOTS, law.ravel() / law.sum()).reshape(law.shape)
    arrived = int(counts[:, :, parent.energy.MARK == 2].sum())
    changed = np.array([end != OFFSET for _, _, _, end in keys])
    dial_change = np.any(
        ENERGY_LABELS[None, :] != ENERGY_LABELS[parent.energy.STARTS, None], axis=-1
    )
    return {
        "arrival": arrived,
        "terminal_store_change": int(counts[changed].sum()),
        "terminal_dial_change": int(counts[:, dial_change].sum()),
        "banks": [
            {
                "signs": list(key[:2]),
                "intermediate": key[2],
                "terminal": key[3],
                "counts": parent.energy.deposit(row),
            }
            for key, row in zip(keys, counts, strict=True)
            if np.any(row)
        ],
    }


def run(center, topology):
    excerpt = parent.center_excerpt(center, topology)
    _, held = parent.replay_center(excerpt)
    archived = json.loads(REGISTERED.read_text())
    assert excerpt["archive_file_sha256"] == archived["center_records_sha256"]
    assert excerpt["topology_source_digest"] == archived["topology_sha256"]
    routes = []
    for route in archived["selected"]:
        turns = tuple(
            parent.formation.rotation(*edge, parent.SATURATED)
            for edge in route["edges"]
        )
        frames = spectral_frames(turns)
        branches = {arm: laws(frames, turns, arm) for arm in ARMS}
        read = [
            sorted(set(items) - {OFFSET})
            for items in branches["shared_store"][1].values()
        ]
        assert all(read)
        stations = []
        for seed in SEEDS:
            rng = np.random.default_rng([seed, *route["ports"]])
            by_stop = {}
            for stop in parent.STOPS:
                stock = held[stop][route["ports"][0]]
                frame = frames[0][3:, 3:]
                weights = np.diag(frame.conj().T @ stock @ frame).real.clip(0)
                by_stop[stop] = {
                    arm: acquire(rng, branch, weights)
                    for arm, (branch, _) in branches.items()
                }
                assert (
                    by_stop[stop]["shared_store"]["terminal_dial_change"]
                    == by_stop[stop]["shared_store"]["terminal_store_change"]
                    == 0
                )
                assert (
                    by_stop[stop]["read_store_after_alignment"]["terminal_dial_change"]
                    > 0
                )
                assert by_stop[stop]["store_omits_contact"]["terminal_dial_change"] > 0
            stations.append(by_stop)
        routes.append(
            {
                "ports": route["ports"],
                "available_midpoint_ladder_words_by_first_sign": read,
                "stations": stations,
            }
        )
    return {
        "prior_receipt_sha256": sha256(REGISTERED.read_bytes()).hexdigest(),
        "archive_file_sha256": excerpt["archive_file_sha256"],
        "starts": parent.SHOTS,
        "registered_ladder_start": OFFSET,
        "registered_ladder_capacities_inclusive": [2 * x for x in OFFSET],
        "routes": routes,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("center", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    content = json.dumps(run(opts.center, opts.topology), separators=(",", ":")) + "\n"
    if opts.write:
        RECEIPT.write_text(content)
    elif content != RECEIPT.read_text():
        raise ValueError("Work-store replay differs from its receipt")
    print("Verified the two finite work ladders and all terminal readouts.")
