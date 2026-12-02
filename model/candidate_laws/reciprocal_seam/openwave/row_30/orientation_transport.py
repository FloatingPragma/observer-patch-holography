"""Coherent motion of a charged single through the signed memory of a v3 seam.

Contract the actual seven-stock write, then the quiet guard and unwrite on
every input column. Compare idle, the same signed-head rotation on both
coins, opposite rotations, and an unread copy of the signed head. Only the
+/-1 written-head doublet is driven. All other sectors keep the native law.
Use pi/6 as a declared control angle. Compare one exposure, a doubled
exposure, and a reversed exposure with a retained location reading.

For the repeated control use the first lexicographic shortest simple cycle
of length divisible by four and at least eight in the deposited Level 1
mutually enrolled graph. Alternate the two matchings. On fresh copies of
one tagged weak stock with all other sites vacant, read all destinations
after zero through four periods from every starting site. Include a
dephased walk, all momenta, both bands, and a dimerized pi/6,pi/3 control.
This second service schedule and the head rotations are supplied apparatus.
The native comparison uses ordinary quiet services on the same initial stock.
"""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import LOADS, charged_write
from ..row_26.source_readout import ARCHIVE_HASH, contacts
from ..row_26.exterior_source_probe import OBSERVATIONS

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "orientation-transport.json"
STAGE = HERE.parent / "row_02" / "staged-motion.json"
STAGE_HASH = "5af5bdddec69a775663aff3e461263326f771ec0392ecb940d13fa6989dc4fbb"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def native_blocks(writer=charged_write):
    """Pull back each signed-head matrix unit separately on both coin fibers."""
    stocks = list(product(range(7), repeat=2))
    owner = {}
    counts = {"strict": 0, "equal": 0, "unit_contrast": 0}
    for pair in stocks:
        column = writer(*pair)
        contrast = LOADS[pair[0]] - LOADS[pair[1]]
        counts[{0: "equal", 1: "unit_contrast", 2: "strict"}[abs(contrast)]] += 1
        require(sum(abs(x)**2 for x in column.values()) == 1, "Unnormalized write")
        for label, amplitude in column.items():
            coin, d, x, y = label
            require(coin in (0, 1) and d == contrast and label not in owner, "Invalid source image")
            if abs(d) == 2:
                require(LOADS[x] == LOADS[y] == 1, "Strict write left a sharp extreme")
            owner[label] = (pair, amplitude)
    for pair in stocks:
        column = writer(*pair)
        for coin in (0, 1):
            fiber = {label: z for label, z in column.items() if label[0] == coin}
            require(sum(abs(z)**2 for z in fiber.values()) == sp.Rational(1, 2), "Unbalanced coin")
            for (_, d, x, y), z in fiber.items():
                if abs(d) == 1:
                    require(owner.get((coin, -d, x, y)) == (pair[::-1], z),
                            "Head flip lost the payload, its sign or its orientation")
    return counts


def selected_cycle(adjacency):
    """Canonical cyclic word, ordered first by length, then by owner addresses."""
    def extend(path, length):
        if len(path) == length:
            if path[0] in adjacency[path[-1]] and path[1] < path[-1]:
                return path
            return None
        for peer in sorted(adjacency[path[-1]]):
            if peer > path[0] and peer not in path:
                result = extend(path + [peer], length)
                if result:
                    return result
        return None

    for length in range(8, len(adjacency) + 1, 4):
        for start in range(len(adjacency)):
            cycle = extend([start], length)
            if cycle:
                return cycle
    raise ValueError("No enrolled cycle in the specified domain")


def signed_service(pair, angles, copy=False):
    """Success and dark coin, resolved also by any retained signed-head copy."""
    basis = (pair, pair[::-1])
    require(len(angles) == 2 and abs(LOADS[pair[0]] - LOADS[pair[1]]) == 1, "Invalid quiet doublet")
    columns = [charged_write(*word) for word in basis]
    arms = {}
    for ci, column in enumerate(columns):
        for (coin, sign, x, y), z in column.items():
            for output, gain in ((sign, sp.cos(angles[coin])), (-sign, -sp.I*sp.sin(angles[coin]))):
                memory = output if copy else None
                for ri, target in enumerate(columns):
                    overlap = sp.conjugate(target.get((coin, output, x, y), 0))*z*gain
                    for parity in (0, 1):
                        key = (memory, parity)
                        if key not in arms:
                            arms[key] = sp.zeros(2)
                        arms[key][ri, ci] += (-1)**(parity*coin)*overlap
    require(sum((m.H*m for m in arms.values()), sp.zeros(2)) == sp.eye(2), "Missing quiet outcome")
    return arms


def local_record(stage):
    require(stage["native_operands_high_ballot_then_low"] == [stage["candidate"], stage["vacant_receiver"]]
            and stage["service_rank"] == 2 and stage["sharp_input_candidate_then_receiver"] == [1, 0],
            "Source and receiver contact did not match the two-stock service")
    a = sp.pi/6
    src = sp.Matrix([1, 0])
    arms = signed_service((5, 0), (a, a))
    blank = arms[None, 0]
    opposite = signed_service((5, 0), (a, -a))
    copied = signed_service((5, 0), (a, a), copy=True)
    inverse = signed_service((5, 0), (-a, -a))[None, 0]
    def readings(outputs):
        return [str(sum(abs((m*src)[r])**2 for m in outputs)) for r in range(2)]

    return {"start_home_and_peer": [stage["candidate"], stage["vacant_receiver"]],
            "ordinary_blank_home_peer": readings([signed_service((5, 0), (0, 0))[None, 0]]),
            "one_drive_blank_home_peer": readings([blank]),
            "two_drives_blank_home_peer": readings([blank*blank]),
            "undo_blank_home_peer": readings([inverse*blank]),
            "copy_sign_then_undo_home_peer": readings([inverse*m for m in copied.values()]),
            "copy_sign_then_repeat_home_peer": readings([blank*m for m in copied.values()]),
            "opposite_coin_blank_home_peer": readings([opposite[None, 0]]),
            "opposite_coin_dark_home_peer": readings([opposite[None, 1]])}


def matching(size, parity, angle):
    matrix = np.zeros((size, size), dtype=complex)
    for a in range(parity, size, 2):
        b = (a + 1) % size
        matrix[a, a] = matrix[b, b] = np.cos(angle)
        matrix[a, b] = matrix[b, a] = -1j*np.sin(angle)
    return matrix


def probabilities(matrix):
    return np.abs(matrix)**2


def close(actual, expected, message):
    require(np.allclose(actual, expected, rtol=0, atol=2e-12), message)


def ring(size, a, b, full=False):
    require(size >= 8 and size % 4 == 0, "Incomplete alternating momentum")
    even, odd = matching(size, 0, a), matching(size, 1, b)
    period = odd @ even
    markov = probabilities(odd) @ probabilities(even)
    cells = size // 2
    cell_index = np.arange(cells)
    bands = []
    for j in range(cells):
        k = 2*np.pi*j/cells
        modes = np.zeros((size, 2), dtype=complex)
        modes[::2, 0] = modes[1::2, 1] = np.exp(1j*k*cell_index)/np.sqrt(cells)
        block = modes.conj().T @ period @ modes
        close(period @ modes, modes @ block, "Momentum leaks into omitted sector")
        cosine = np.cos(a)*np.cos(b) - np.sin(a)*np.sin(b)*np.cos(k)
        close(np.trace(block), 2*cosine, "Band trace")
        close(np.linalg.det(block), 1, "Band determinant")
        angle = float(np.arccos(np.clip(cosine, -1, 1)))
        # A trace at a band touching is ill conditioned under arccos.
        if np.allclose(block, np.eye(2), rtol=0, atol=2e-14):
            angle = 0.0
        bands.append([round(-angle, 10), round(angle, 10)])
    alternating = np.zeros(size)
    alternating[::2] = (-1.)**cell_index/np.sqrt(cells)
    evolution = np.eye(size, dtype=complex)
    classical = np.eye(size)
    detector_digest = sha256()
    odd_weight, separation, reverse, all_readings = [], [], [], []
    for n in range(5):
        p, q = probabilities(evolution), classical.copy()
        close(p.sum(axis=0), np.ones(size), "Missing detector address")
        close(q.sum(axis=0), np.ones(size), "Lost unread-environment outcomes")
        # Bind every address at fixed precision in starting-home then receiver order.
        for panel in (p, q):
            detector_digest.update(np.rint(panel.T * 2**36).astype("<u8").tobytes())
        odd_probability = probabilities(evolution @ alternating)[1::2].sum()
        close(odd_probability, np.sin(n*(a-b))**2, "Alternating input odd-site reading")
        odd_weight.append(round(float(odd_probability), 10))
        separation.append(round(float(np.max(0.5*abs(p-q).sum(axis=0))), 10))
        undo = np.linalg.matrix_power(even.conj().T @ odd.conj().T, n) @ evolution
        close(undo, np.eye(size), "Coherent reversal failed")
        unread_return = np.linalg.matrix_power(markov.T, n) @ q
        reverse.append(round(float(np.diag(unread_return).min()), 10))
        if full:
            all_readings.append({"periods": n, "coherent": p.T.round(12).tolist(),
                                 "site_copied_after_each_matching": q.T.round(12).tolist()})
        evolution = period @ evolution
        classical = markov @ classical
    result = {"every_detector_q36_u64le_sha256": detector_digest.hexdigest(),
              "eigenphases_per_period": bands, "alternating_preparation_odd_probability": odd_weight,
              "max_localized_total_variation_after_copy": separation, "min_copied_reverse_return": reverse}
    if full:
        result["every_start_and_receiver"] = all_readings
    return result


def readout(full=False):
    require(sha256(OBSERVATIONS.read_bytes()).hexdigest() == ARCHIVE_HASH, "Changed service source")
    require(sha256(STAGE.read_bytes()).hexdigest() == STAGE_HASH, "Changed staged receipt")
    stage = json.loads(STAGE.read_bytes())
    with np.load(OBSERVATIONS, allow_pickle=False) as data:
        adjacency = [set() for _ in data["neighbors"]]
        for _, u, v, _, _ in contacts(data["neighbors"], data["reverse"], data["primary_rows"], data["primary_rows"]):
            adjacency[u].add(v)
            adjacency[v].add(u)
    cycle = selected_cycle(adjacency)
    runs = {name: ring(len(cycle), a, b, full) for name, a, b in
            (("ordinary", 0, 0), ("uniform_drive", np.pi/6, np.pi/6),
             ("dimerized_drive", np.pi/6, np.pi/3))}
    return {"seven_stock_columns": native_blocks(), "stage_sha256": STAGE_HASH,
            "level1_source_sha256": ARCHIVE_HASH, "level1_enrolled_cycle": cycle,
            "staged_contact": local_record(stage),
            "rings": runs}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--outcomes", action="store_true")
    args = parser.parse_args()
    result = readout(args.outcomes)
    if args.verify:
        require(json.dumps(result, indent=2, allow_nan=False) + "\n" == RECEIPT.read_text(encoding="utf-8"),
                "Transport receipt differs")
        print("Verified native write, enrolled cycle, both bands and detector controls.")
    else:
        print(json.dumps(result, indent=2))
