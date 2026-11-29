"""Read eight two-triplet modes and the antisymmetric three-triplet mode after native release."""
from functools import reduce
from itertools import combinations, permutations, product

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell, rotations
from model.experiments.interval_echo_consensus.signed_effects.sequential import grid_counts
from ..observer_catalogue import collective, local

SHOTS = 32_768
SEED = 491753
PHASE = np.exp(2j * np.pi / 3)
AXES = [np.eye(3)] + [PHASE ** (a * np.arange(3)[:, None]**2
                                  + np.outer(np.arange(3), np.arange(3))) / np.sqrt(3) for a in range(3)]
PAIRS = list(combinations(range(3), 2))
PLATE = np.diag([1j, -1j, 1])


def density(vector):
    return np.outer(vector, vector.conj())


def pair_modes():
    modes = {"trace": np.eye(3) / np.sqrt(3),
             "g3": np.diag([1, -1, 0]) / np.sqrt(2),
             "g8": np.diag([1, 1, -2]) / np.sqrt(6)}
    for (a, b), (real, imaginary) in zip(PAIRS, (("g1", "g2"), ("g4", "g5"), ("g6", "g7")), strict=True):
        edge = np.zeros((3, 3))
        edge[a, b] = 1
        modes[real] = (edge + edge.T) / np.sqrt(2)
        modes[imaginary] = 1j * (edge.T - edge) / np.sqrt(2)
    return {name: m.reshape(9) for name, m in modes.items()}


def determinant():
    vector = np.zeros((3, 3, 3))
    for perm in permutations(range(3)):
        vector[perm] = np.linalg.det(np.eye(3)[list(perm)]) / np.sqrt(6)
    return vector.ravel()


def native_release(rho, ports, bits, rng):
    """Propagate the actual sharp-sector marginals for the independent-stock bookings."""
    size = len(ports)
    local_sectors = [0] * 12
    stocks = [law.SECTORS[0] / 3 for _ in range(12)]
    for i, (p, b) in enumerate(zip(ports, bits, strict=True)):
        local_sectors[p] = b
        blocks = np.moveaxis(rho.reshape((3,) * (2*size)), (i, size+i), (0, size))
        marginal = np.einsum("aibi->ab", blocks.reshape(3, -1, 3, 3**(size-1)))
        block = slice(3*b, 3*b+3)
        stocks[p] = np.zeros((6, 6), dtype=complex)
        stocks[p][block, block] = marginal
    history, frames = local.service(stocks, 37, rng)
    observed = local.full_word(stocks, rng)
    axes = collective.reference_axes(history, [int(s) for s in observed])
    relative = []
    for p in ports:
        b = int(observed[p])
        block = slice(3*b, 3*b+3)
        relative.append(axes[p].conj().T @ frames[p][block, block])
    transform = reduce(np.kron, relative)
    return history, observed, transform @ rho @ transform.conj().T


def measure_tags(rho, bases, rng):
    basis = reduce(np.kron, bases)
    probabilities = np.diag(basis.conj().T @ rho @ basis).real
    if min(probabilities) < -1e-10 or abs(sum(probabilities) - 1) > 1e-10:
        raise ArithmeticError("incomplete terminal tag distribution")
    probabilities = np.maximum(probabilities, 0)
    # Integer-only draws give the same counts on every platform; the tolerance is the
    # completeness check above, since 27 grid roundings can exceed the default budget.
    return grid_counts(rng, SHOTS, probabilities / probabilities.sum(), tolerance=1e-10).tolist()


def pair_weights():
    # Four orthonormal qutrit bases give the dual frame P - I/4 for reconstruction.
    dual = [[density(m[:, j]) - np.eye(3)/4 for j in range(3)] for m in AXES]
    weights = {}
    for name, vector in pair_modes().items():
        weights[name] = np.array([[np.vdot(vector, np.kron(a, b) @ vector).real
                                   for a, b in product(u, v)] for u, v in product(dual, repeat=2)])
    return weights


def read_pair(counts, weights, comparisons):
    banks = np.asarray(counts)
    if banks.shape != (16, 9) or np.any(banks < 0) or np.any(banks.sum(axis=1) != SHOTS):
        raise ValueError("the pair reader needs all sixteen tagged banks")
    log = np.log(2 * comparisons / .005)
    intervals = {}
    for name, w in weights.items():
        estimate = (banks * w).sum() / SHOTS
        half = np.sqrt(log * np.sum(np.ptp(w, axis=1)**2) / (2 * SHOTS))
        intervals[name] = [float(np.floor(1e6 * np.clip(estimate - half, 0, 1))/1e6),
                           float(np.ceil(1e6 * np.clip(estimate + half, 0, 1))/1e6)]
    return {"matched_modes": [name for name, (lo, _) in intervals.items() if lo > .5],
            "fidelity_intervals": intervals}


def pair_survey(rng):
    modes, weights = pair_modes(), pair_weights()
    recipes = [(name, "native") for name in sorted(modes)]
    recipes += [("g4", setting) for setting in ("dephased source", "two fundamentals", "fundamental and conjugate")]
    comparisons = len(recipes) * 2 * len(modes)
    labs, key = {}, {}
    for i, index in enumerate(rng.permutation(len(recipes))):
        source, setting = recipes[index]
        lot = f"C{i+1:02}"
        key[lot] = {"source": source, "setting": setting}
        labs[lot] = []
        for _ in range(2):
            chart = list(rotations()[rng.integers(60)])
            ports = [chart[0], chart[1]]
            rho = density(modes[source])
            if setting == "dephased source":
                rho = np.diag(rho.diagonal())
            history, word, released = native_release(rho, ports, (0, 0), rng)
            if setting in ("two fundamentals", "fundamental and conjugate"):
                plate = np.kron(PLATE, PLATE if setting == "two fundamentals" else PLATE.conj())
                released = plate @ released @ plate.conj().T
            counts = [measure_tags(released, pair, rng) for pair in product(AXES, repeat=2)]
            labs[lot].append({"ports": ports, "bookings": history, "sector_word": word,
                              "joint_tag_counts": counts, "reader": read_pair(counts, weights, comparisons)})
    # Common turns conjugate a mode matrix by a real rotation, preserving transpose parity and trace.
    sectors = [["trace"], ["g2", "g5", "g7"], ["g1", "g3", "g4", "g6", "g8"]]
    leakage = 0.
    for edge in local.EDGES:
        turn = law.seam_kraus(edge, np.sqrt(2/3))[0][:3, :3]
        rotation = np.kron(turn, turn)
        for first, second in permutations(sectors, 2):
            for a, b in product(first, second):
                leakage = max(leakage, abs(np.vdot(modes[a], rotation @ modes[b]))**2)
    return {"comparisons": comparisons, "archives": labs, "source_key": key,
            "common_native_rotation_sectors": sectors, "oriented_seams_checked": len(local.EDGES),
            "maximum_between_sector_probability_rounded_up": float(np.ceil(leakage*1e15)/1e15)}


def relative_sector_count(word, reference):
    if (len(word) != 3 or set(word) - {"0", "1"} or sum(reference.values()) != SHOTS
            or any(len(w) != 3 or set(w) - {"0", "1"} or count < 0 for w, count in reference.items())):
        raise ValueError("the material reference requires complete three-bit readings")
    marks = {w.count("1") for w, count in reference.items() if count}
    if len(marks) != 1 or not marks.issubset({1, 2}):
        raise ValueError("the material reference must give a definite one- or two-mark total")
    return word.count("1") - marks.pop()


def face_reading(counts, word, reference, comparisons):
    banks = np.asarray(counts)
    if banks.shape != (4, 27) or np.any(banks < 0) or np.any(banks.sum(axis=1) != SHOTS):
        raise ValueError("the three-port reader needs all four tagged banks")
    words = np.array(list(product(range(3), repeat=3)))
    same = np.array([banks[:, words[:, a] == words[:, b]].sum(axis=1) for a, b in PAIRS])
    estimate = 1 - same.sum() / (3 * SHOTS)
    # Twelve simultaneous one-sided Hoeffding upper bounds give a lower fidelity bound.
    radius = np.sqrt(np.log(comparisons/.005) / (2 * SHOTS))
    lower = float(np.floor(1e6 * max(0., estimate - 4 * radius))/1e6)
    return {"sector_word": word, "signed_material_reading": relative_sector_count(word, reference),
            "equal_pair_counts_by_basis": same.tolist(), "determinant_fidelity_lower": lower,
            "certified_tripartite_entanglement": lower > 1/3}


def nucleon_survey(rng, conjugate_reference_rng):
    recipes = [("100", "determinant"), ("110", "determinant"), ("100", "classical permutation"),
               ("110", "independent"), ("100", "one unread internal measurement"), ("100", "equal-tag coherent triple")]
    clean = density(determinant())
    digits = np.array(list(product(range(3), repeat=3)))
    comparisons = len(recipes) * 2 * 4 * len(PAIRS)
    labs, key = {}, {}
    for i, index in enumerate(rng.permutation(len(recipes))):
        bits, setting = recipes[index]
        lot = f"B{i+1:02}"
        key[lot] = {"sector_source": bits, "internal_source_or_control": setting}
        labs[lot] = []
        for _ in range(2):
            chart = rotations()[rng.integers(60)]
            face = [chart[p] for p in cell().faces()[0]]
            rho = clean
            if setting == "classical permutation":
                rho = np.diag(clean.diagonal())
            elif setting == "independent":
                rho = np.eye(27)/27
            elif setting == "equal-tag coherent triple":
                rho = density(np.all(digits == digits[:, :1], axis=1) / np.sqrt(3))
            history, word, released = native_release(rho, face, list(map(int, bits)), rng)
            if setting == "one unread internal measurement":
                # Forget one port's coordinate tag in the frame reconstructed from its history.
                released = released * (digits[:, 0, None] == digits[None, :, 0])
            counts = [measure_tags(released, [basis] * 3, rng) for basis in AXES]
            reference = dict(zip(("100", "010", "001"), grid_counts(rng, SHOTS, [1/3]*3).tolist(), strict=True))
            conjugate_reference = dict(zip(("011", "101", "110"),
                                            grid_counts(conjugate_reference_rng, SHOTS, [1/3]*3).tolist(), strict=True))
            sharp = "".join(word[p] for p in face)
            labs[lot].append({"ports_in_lab_chart": face, "bookings": history, "joint_sector_word": sharp,
                              "local_tag_triples_by_basis": counts, "source_off_reference_count_by_word": reference,
                              "two_mark_reference_count_by_word": conjugate_reference,
                              "reading_with_two_mark_reference": relative_sector_count(sharp, conjugate_reference),
                              "reader": face_reading(counts, sharp, reference, comparisons)})
    return {"comparisons": comparisons, "archives": labs, "source_key": key}


def run():
    first, second, reference = np.random.SeedSequence(SEED).spawn(3)
    return {"seed": SEED, "trials_per_basis": SHOTS, "bookings_per_release": 37,
            "joint_confidence_at_least": .99,
            "two_triplet_modes": pair_survey(np.random.default_rng(first)),
            "three_triplet_faces": nucleon_survey(np.random.default_rng(second), np.random.default_rng(reference))}
