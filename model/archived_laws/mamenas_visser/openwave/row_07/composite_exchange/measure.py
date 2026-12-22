"""Both-dimensional Fourier fringe of two entire parity-prepared dimers."""

import argparse
import gzip
import hashlib
import json
import math
from itertools import permutations, product
from pathlib import Path

import numpy as np

from model.executable_model import cell
from ...row_03.weighed_return.instrument import source
from ..whole_exchange import exchange
from ..whole_exchange.__main__ import load_sources, rest

HERE = Path(__file__).resolve().parent
SIGNS = tuple(product((1, -1), repeat=3))
PARITIES = tuple(product((1, -1), repeat=2))
PHASES = tuple(product(range(4), repeat=2))
ANGLES = np.array((0.0, 0.5, 1.0, 1.5)) * np.pi
SHOTS = 2**36
SEEDS = (743071, 743089)
TRIPLE_SIGN = np.prod(SIGNS, axis=1)


def faces():
    board = cell()
    edges = set(board.seams)
    return next(
        (first, second)
        for first in board.faces()
        for other in board.faces()
        if not set(first) & set(other)
        for second in permutations(other)
        if all(tuple(sorted((first[i], second[i]))) in edges for i in (0, 1))
    )


def lanes_and_source():
    lanes = faces()
    excerpt, contrast, _ = load_sources()
    _, raw, modes, _, _ = source(excerpt, 4, contrast)
    sector = rest.sphere.first_word(excerpt)[4]
    for lane in lanes:
        for edge in exchange.LOCAL_EDGES:
            for s in (0.0, math.sqrt(2)):
                np.testing.assert_allclose(
                    exchange.local_pulse(lane, edge, modes, sector, s),
                    np.eye(27),
                    rtol=0.0,
                    atol=1e-12,
                )
    for i in (0, 1):
        rung = (lanes[0][i], lanes[1][i], lanes[0][2])
        for s in (0.0, math.sqrt(2)):
            np.testing.assert_allclose(
                exchange.local_pulse(rung, (0, 1), modes, sector, s),
                np.eye(27),
                rtol=0.0,
                atol=1e-12,
            )
    return lanes, np.abs(modes.conj().T @ raw) ** 2


def lane_maps():
    start = np.column_stack(
        [exchange.ket((a, b, 0)) for a, b in product((1, 2), repeat=2)]
    )
    visits = np.array([word[0] == 0 for word in exchange.WORDS])
    swap = [exchange.permutation(edge) for edge in exchange.LOCAL_EDGES]
    maps = []
    for signs in SIGNS:
        first = (start + signs[0] * swap[0] @ start) / 2
        paths = []
        for visited in (False, True):
            wave = first * (visits == visited)[:, None]
            for op, sign in zip(swap[1:], signs[1:], strict=True):
                wave = (wave + sign * op @ wave) / 2
            paths.append(wave)
        maps.append(paths)
    return np.array(maps)


def dimer_pair(a, b):
    def state(sign):
        out = np.zeros((2, 2))
        out[0, 1], out[1, 0] = 1 / math.sqrt(2), sign / math.sqrt(2)
        return out

    return np.einsum("ik,jl->ijkl", state(a), state(b)).reshape(4, 4)


def gram_table(maps, prepared):
    # Compute amplitudes on both full 27-mode triangles before reading either vacancy.
    vacancy = np.array(
        [
            [word.count(0) == 1 and word[j] == 0 for word in exchange.WORDS]
            for j in range(3)
        ]
    )
    gram = np.zeros((8, 8, 3, 3, 4, 4), complex)
    for s, t in product(range(8), repeat=2):
        paths = np.array(
            [maps[s, i] @ prepared @ maps[t, j].T for i, j in product((0, 1), repeat=2)]
        )
        for x, y in product(range(3), repeat=2):
            cols = paths[:, vacancy[x], :][:, :, vacancy[y]].reshape(4, -1)
            gram[s, t, x, y] = cols.conj() @ cols.T
    return gram


def tables(gram, arm):
    if arm == "record":
        gram = gram * (
            np.array([0, 0, 1, 1])[:, None] == np.array([0, 0, 1, 1])[None, :]
        )
    panels = []
    for a, b in PHASES:
        p, q = np.exp(1j * ANGLES[[a, b]])
        factors = np.array([1, q, p, p * q * (-1 if arm == "joint_phase" else 1)])
        probabilities = np.einsum("i,...ij,j->...", factors.conj(), gram, factors).real
        np.testing.assert_allclose(probabilities.sum(), 1.0, rtol=0.0, atol=1e-12)
        if probabilities.min() < -1e-13:
            raise ValueError("negative pair probability")
        panels.append(np.maximum(probabilities, 0))
    return np.array(panels)


def coefficient(panels):
    home = panels[:, :, :, 2, 2]
    return 4 * sum(
        np.exp(-1j * (ANGLES[a] + ANGLES[b])) * (TRIPLE_SIGN @ p @ TRIPLE_SIGN)
        for (a, b), p in zip(PHASES, home, strict=True)
    )


def run():
    lanes, q = lanes_and_source()
    optical = [q[1], q[2], q[1], q[2]]
    flags = list(product((0, 1), repeat=4))
    admission = [
        math.prod(p if flag else 1 - p for p, flag in zip(optical, word, strict=True))
        for word in flags
    ]
    maps = lane_maps()
    sources = [gram_table(maps, dimer_pair(a, b)) for a, b in PARITIES]
    output, raw = {}, {}
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    for arm in ("native", "record", "joint_phase"):
        laws = [tables(g, arm) for g in sources]
        predicted = [coefficient(v) for v in laws]
        labs = []
        for seed, rng in zip(SEEDS, rngs, strict=True):
            optical_banks = []
            counts = [[] for _ in PARITIES]
            for n, _ in enumerate(PHASES):
                delta = rng.multinomial(SHOTS, admission)
                admitted = rng.multinomial(delta[-1], [0.25] * 4)
                optical_banks.append(
                    {
                        "four_heralds": delta.tolist(),
                        "two_internal_signs": admitted.tolist(),
                    }
                )
                for j, law in enumerate(laws):
                    bank = rng.multinomial(
                        admitted[j], (law[n] / law[n].sum()).ravel()
                    ).reshape(8, 8, 3, 3)
                    counts[j].append(bank)
            measured = []
            radii = []
            for j, rows in enumerate(counts):
                banks = np.array(rows)
                den = banks.sum(axis=(1, 2, 3, 4))
                z = coefficient(banks / den[:, None, None, None, None])
                # 8 real and 8 imaginary signed phase components per estimate; abs coefficient 4.
                radius = 32 * math.sqrt(
                    2 * math.log(2 * (2 * 3 * 4 * 16) / 0.01) / min(den)
                )
                measured.append([round(float(z.real), 9), round(float(z.imag), 9)])
                radii.append(math.ceil(radius * 1e9) / 1e9)
                raw[f"{arm}/{seed}/{j}"] = banks.tolist()
            labs.append(
                {
                    "seed": seed,
                    "optical_and_internal_heralds": optical_banks,
                    "coefficient_XY": measured,
                    "simultaneous_99_radius": radii,
                }
            )
        output[arm] = {
            "predicted_XY": np.round(
                [[z.real, z.imag] for z in predicted], 12
            ).tolist(),
            "labs": labs,
        }
    packed = (json.dumps(raw, separators=(",", ":")) + "\n").encode()
    result = {
        "law": "Mamenas–Visser Q=0, same-sector compensated retained comparisons",
        "faces": lanes,
        "source_levels_axial_plus_minus": np.round(q, 12).tolist(),
        "shots_per_setting": SHOTS,
        "four_optical_herald_flag_order": flags,
        "internal_parity_order": PARITIES,
        "single_lane_record_order": SIGNS,
        "phase_quarters": PHASES,
        "raw_indexing": "arm/lab/parity_index maps to [16 phase pairs][8 words][8 words][3 final vacancies][3 final vacancies]",
        "raw_uncompressed_sha256": hashlib.sha256(packed).hexdigest(),
        "results": output,
    }
    return json.dumps(result, indent=2, allow_nan=False) + "\n", packed


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--write", action="store_true")
    save = args.parse_args().write
    report, raw = run()
    out, banks = HERE / "results.json", HERE / "counts.json.gz"
    if save:
        out.write_text(report)
        banks.write_bytes(gzip.compress(raw, mtime=0))
    elif out.read_text() != report or gzip.decompress(banks.read_bytes()) != raw:
        raise SystemExit("The complete dimer exchange receipt differs.")
    print(
        "Both composite parities, joint crossings, two controls and all source refusals reproduced."
    )
