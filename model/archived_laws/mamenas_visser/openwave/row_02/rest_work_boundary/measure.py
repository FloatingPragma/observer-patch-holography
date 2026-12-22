"""Qualify a common receiver on marked material and an independently clocked control."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest
from ..released_energy_receiver import control_reset as clock
from ..singleton_removal import measure as singleton

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (271927, 271943)
STARTS = 2**21
DIAL_STARTS = 2**26
TOL = 5e-12
LOADS = ("00", "10", "01", "11")
SIGNS = (1, -1)
WORDS = tuple(product(SIGNS, repeat=4))
# A, B, the common receiver, first inventory outlet, second inventory outlet.
APPOINTMENTS = ((0, 2), (2, 3), (1, 2), (2, 4))
MASKS = 1 << np.arange(5)
LABELS = np.indices((6,) * 5).reshape(5, -1)
POPULATION = LABELS >= 3
SECTOR_MASK = MASKS @ POPULATION
BINS = 3 * SECTOR_MASK + LABELS[2] % 3
POPCOUNT = np.array([mask.bit_count() for mask in range(32)])
TOTAL_NUMBER = POPCOUNT[SECTOR_MASK]
PAIR_NUMBER = TOTAL_NUMBER * (TOTAL_NUMBER - 1) // 2
PAIR_OFFSET = 0.73
METER_GAP = np.pi / 11
law = singleton.law


def check(observed, expected):
    np.testing.assert_allclose(observed, expected, atol=TOL, rtol=0)


def carrier_schedule(source, original_edge):
    a = int(source.rsplit("/", 1)[1])
    c = next(q for q in original_edge if q != a)
    neighbors = {
        p: {v if p == u else u for u, v in law.LABELLING if p in (u, v)}
        for p in range(12)
    }
    b = min(neighbors[c] - neighbors[a] - {a})
    outlets = sorted(neighbors[c] - {a, b})[:2]
    sites = (a, b, c, *outlets)
    assert b not in neighbors[a] and b in neighbors[c]
    edges = [tuple(sorted((sites[i], sites[j]))) for i, j in APPOINTMENTS]
    assert len(set(sites)) == 5 and all(edge in law.LABELLING for edge in edges)
    return sites, edges


def addressed_booking_proof(edges):
    """Check the two local sector blocks and both formalisms of native service."""
    marked = np.diag(law.SECTORS[1])
    number = (marked[:, None] + marked[None, :]).ravel()
    separated = number[:, None] != number[None, :]
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    for edge in set(edges):
        for setting in law.CONTRAST_RANGE:
            products = law.pair_kraus(law.seam_kraus(edge, setting))
            for operator in products:
                check(operator[separated], 0)
                for sign in SIGNS:
                    retained = operator @ (np.eye(36) + sign * swap) / 2
                    check(retained[separated], 0)


def rotate_port(wave, axis, turn):
    return np.moveaxis(np.tensordot(turn, wave, axes=(1, axis)), 0, axis)


def native_law(inputs, pulses, analysis, shift):
    initial = inputs[0]
    for state in inputs[1:]:
        initial = np.multiply.outer(initial, state)
    rows = {(): initial}
    center_phase = np.exp(-1j * shift * PAIR_NUMBER).reshape((6,) * 5)
    for (a, b), turns in zip(APPOINTMENTS, pulses, strict=True):
        corrected = {}
        for prefix, incoming in rows.items():
            for sign, turn in zip(SIGNS, turns, strict=True):
                wave = (incoming + sign * incoming.swapaxes(a, b)) / 2
                wave = rotate_port(rotate_port(wave, a, turn), b, turn)
                corrected[(*prefix, sign)] = center_phase * wave
        rows = corrected
    out = []
    for word in WORDS:
        wave = rotate_port(rows[word], 2, analysis.conj().T)
        tally = np.bincount(BINS, weights=abs(wave.ravel()) ** 2, minlength=32 * 3)
        out.append(tally.reshape(32, 3))
    result = np.stack(out)
    check(result.sum(), 1)
    return result


def meter_calibration(rng):
    return {
        "adjacent": clock.clock(rng, METER_GAP),
        "held_two_step": clock.clock(rng, 2 * METER_GAP),
        "held_three_step": clock.clock(rng, 3 * METER_GAP),
        "prepared_level_reads": [
            counts(rng, np.eye(4)[j], DIAL_STARTS).tolist() for j in range(4)
        ],
    }


def control_law(inputs, nonlinear):
    """Construct the supplied reversible read on two addresses and neutral memory."""
    maps = {}
    for left, right in product(range(6), repeat=2):
        left_mark, right_mark = left >= 3, right >= 3
        number = left_mark + right_mark
        meter = number + int(nonlinear and number == 2)
        before = (left, right, 0, 0)
        if number == 0:
            maps[before] = before
            continue
        restored = (0 if left_mark else left, 0 if right_mark else right)
        destination = (*restored, meter, 1 + 6 * left + right)
        assert destination not in maps and destination[-1] > 0 and destination[2] > 0
        maps[before] = destination
        maps[destination] = before
    for x, y in maps.items():
        assert maps[y] == x
    stock = np.kron(*inputs[:2]).reshape(6, 6)
    # Work receiver level, marks still in the lab, and whether neutral memory took a payload.
    probabilities = np.zeros((4, 3, 2))
    for (i, j), amplitude in np.ndenumerate(stock):
        left, right, level, memory = maps[i, j, 0, 0]
        final_material = int(left >= 3) + int(right >= 3)
        probabilities[level, final_material, int(memory > 0)] += abs(amplitude) ** 2
    check(probabilities.sum(), 1)
    return probabilities


def anchored_counterexample(shift):
    # The same isolated single-source anchor in both hypotheses. Used only
    # to give the scale of the remaining unidentifiable work difference.
    return [float(511 * n + shift * n * (n - 1) / 2) for n in range(3)]


def run():
    source_bytes = singleton.ARCHIVE.read_bytes()
    original = json.loads(singleton.HERE.joinpath("results.json").read_text())
    items = list(singleton.sources(json.loads(gzip.decompress(source_bytes))))
    assert len(items) == original["singleton_count"] == 18
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    station_calibrations = [meter_calibration(rng) for rng in rngs]
    records = {}
    max_change = 0.0
    for source, edge, mark, _ in items:
        sites, edges = carrier_schedule(source, edge)
        rails, _ = singleton.instrument(edge, "native")
        clear_frame, marked_frame = (rail[0] for rail in rails)
        basis = np.zeros((6, 6), complex)
        basis[:3, :3], basis[3:, 3:] = clear_frame, marked_frame
        clear = basis[:, 0]
        loaded = np.r_[np.zeros(3), mark]
        for stock in (clear, loaded):
            check(np.vdot(stock, stock), 1)
        pulses = [singleton.instrument(e, "native")[1] for e in edges]
        cohorts = {}
        for label in LOADS:
            a, b = map(int, label)
            inputs = (
                loaded if a else clear,
                loaded if b else clear,
                clear,
                clear,
                clear,
            )
            law_native = native_law(inputs, pulses, basis, 0)
            shifted = native_law(inputs, pulses, basis, PAIR_OFFSET)
            delta = float(np.max(abs(law_native - shifted)))
            max_change = max(max_change, delta)
            check(law_native, shifted)
            check(law_native[:, POPCOUNT != a + b], 0)
            ready = a + b
            read_frame = [basis.conj().T @ stock for stock in inputs[:2]]
            controls = [control_law(read_frame, n > 0) for n in range(2)]
            for n, model in enumerate(controls):
                goal = np.zeros((4, 3, 2))
                goal[ready + int(n > 0 and ready == 2), 0, int(ready > 0)] = 1
                check(model, goal)
            cohorts[label] = [
                {
                    "native": [
                        [int(i), int(n)]
                        for i, n in enumerate(counts(rng, law_native, STARTS).ravel())
                        if n
                    ],
                    "supplied_control_a_b": [
                        counts(rng, model, STARTS).tolist() for model in controls
                    ],
                }
                for rng in rngs
            ]
        records[source] = {"ports": sites, "contact_order": edges, "cohorts": cohorts}

    # Also cover every archived internal edge for the generic no-go argument.
    addressed_booking_proof(law.LABELLING)
    inputs = (
        HERE / "DESIGN.md",
        Path(__file__),
        singleton.ARCHIVE,
        Path(singleton.__file__),
        singleton.HERE / "results.json",
        Path(law.__file__),
        Path(clock.__file__),
    )
    return {
        "schema": "oph.mamenas-visser.ow02.rest-work-boundary.v1",
        "sha256": {
            p.relative_to(HERE.parents[5]).as_posix(): digest(p) for p in inputs
        },
        "axis_order": [
            "four-sign word",
            "five-address material bit mask",
            "common-port clock level",
        ],
        "native_shape": [16, 32, 3],
        "sign_words": WORDS,
        "starts_per_arm": STARTS,
        "seeds": SEEDS,
        "independent_receiver_calibrations": station_calibrations,
        "maximum_central_pair_shift_probability_residual": max_change,
        "enumerated_internal_edges": len(law.LABELLING),
        "hypothetical_anchored_energies_keV": [
            anchored_counterexample(0),
            anchored_counterexample(127.75),
        ],
        "sources": records,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    body = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(body, mtime=0))
    elif body != gzip.decompress(RECEIPT.read_bytes()):
        raise SystemExit("The native boundary audit differs from its receipt")
    print(
        "Matched 00/10/01/11 arms, full inventory and independent work sensitivity verified."
    )


if __name__ == "__main__":
    main()
