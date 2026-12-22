"""Sector returns from broad sources and a direct host–defect phase comparison."""
from itertools import product

import numpy as np
from scipy.sparse.csgraph import shortest_path

from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import cell
from model.experiments.mamenas_visser.__main__ import overlap_records, rank_one

SHOTS = 2**20
# A perfect matching of the registered seams. The local effects commute across this cover.
COVER = ((0, 1), (2, 3), (4, 5), (6, 7), (8, 9), (10, 11))


def projector(ket):
    return np.outer(ket, ket.conj())


def histogram(rng, probabilities, shots=SHOTS):
    values = np.asarray(probabilities, dtype=float)
    if not np.isfinite(values).all() or values.min() < -2e-12 or abs(values.sum() - 1) > 2e-12:
        raise ArithmeticError("incomplete or negative detector distribution")
    # Canonicalize numerical zero and unit endpoints only after checking raw completeness.
    values = np.maximum(0, values.round(13))
    draws = rng.multinomial(shots, values.ravel() / values.sum())
    return {"probability": values.tolist(), "draws": draws.reshape(values.shape).tolist()}


def geometry():
    distances = shortest_path(cell().adjacency(), directed=False, unweighted=True).astype(int)
    antipodes = distances.argmax(axis=1)
    left = [a for a, b in enumerate(antipodes) if a < b]
    right = [int(antipodes[a]) for a in left]
    return distances, antipodes, left, right


def address_records(rng, readback_contrast, calibration_rng):
    distances, _, left, right = geometry()
    sources = {"one_excess": [(a,) for a in range(12)], "one_vacancy": [(a,) for a in range(12)],
               "two_independent_excesses": list(product(left, right)), "bulk": [()]}
    tables = {}
    for name, addresses in sources.items():
        host = int(name == "one_vacancy")
        fraction = len(addresses[0]) / 12
        marginal = (1 - fraction) * mv.SECTORS[host]/3 + fraction * rank_one(np.eye(3)[0], 1-host)
        bookings = []
        for edge in COVER:
            # Book all disjoint seams from independent clones of the unrevealed source.
            calibration = overlap_records(marginal, marginal, calibration_rng, SHOTS, alpha=.005)
            bookings.append({"edge": list(edge), "swap_bank": calibration})
            for setting in (np.sqrt(calibration["phi_estimate"]), readback_contrast):
                pairs = mv.pair_kraus(mv.seam_kraus(edge, setting))
                for op, (a, b) in zip(pairs, product(range(2), repeat=2), strict=True):
                    effect = np.kron(mv.SECTORS[a], mv.SECTORS[b])
                    if max(abs(op.conj().T @ op-effect).max(), abs(effect @ op-op).max()) > 1e-12:
                        raise ArithmeticError("sector words fail to identify both full-cover readings")
        # On this checked instrument, each word projects onto its matching source amplitudes.
        # Products of independent uniform source amplitudes give equal probabilities here.
        counts = histogram(rng, np.full(len(addresses), 1 / len(addresses)))["draws"]
        words = []
        for sites, count in zip(addresses, counts, strict=True):
            word = "".join(str(int((i in sites) != (name == "one_vacancy"))) for i in range(12))
            words.append({"sector_word": word, "draws": count, "repeat_word": word})
        tables[name] = {"initial_cover_bookings": bookings, "equiprobable_words": len(words),
                        "words": words, "all_other_words_probability": 0}
    distances_of_pairs = np.array([distances[a, b] for a, b in sources["two_independent_excesses"]])
    weights = np.bincount(distances_of_pairs, minlength=4)[1:]
    if weights[-1] != 6 or len(left) != len(right) or len(left) != 6:
        raise ArithmeticError("the six separated two-source preparations are missing")
    # Independent erroneous records in the weak instrument, followed by a sharp full check.
    weak_repeat = (.75**12)
    return {"cover": COVER, "source_regions": [left, right], "source_tables": tables,
            "two_source_placements_by_distance_1_2_3": weights.tolist(),
            "native_full_word_repeat": 1, "two_port_effect_and_support_tolerance": 1e-12,
            "unsharp_match_then_sharp": histogram(rng, [weak_repeat, 1 - weak_repeat])}


def mode_frame(edge, sector, contrast):
    """Set the axial and circular analyzers from public geometry and the booking."""
    v, w = mv.port_vectors()[sector][list(edge)]
    axis = contrast * (v + w) / 4 + contrast**2 * np.cross(v, w) / 8
    axis /= np.linalg.norm(axis)
    x = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
    x /= np.linalg.norm(x)
    y = np.cross(axis, x)
    return tuple(np.pad(k, (3 * sector, 3 * (1 - sector)))
                 for k in (axis, (x + 1j * y) / np.sqrt(2)))


def analyzers(a, b, hand):
    z = 1 if hand == "X" else 1j
    plus, minus = (projector((a + sign * z * b) / np.sqrt(2)) for sign in (1, -1))
    return (plus, minus, np.eye(6) - plus - minus)


def formation(rng, edge, contrast):
    axes = [mode_frame(edge, k, contrast)[0] for k in (0, 1)]
    start = projector((axes[0] + axes[1]) / np.sqrt(2))
    unitary = sum(mv.seam_kraus(edge, contrast))
    result = {}
    for mode, strength in (("registered", 1.), ("unsharp", .75)):
        for phase, factor in (("zero", 1), ("quarter_turn", 1j)):
            shifted = unitary @ (mv.SECTORS[0] + factor * mv.SECTORS[1])
            ops = [shifted @ (np.sqrt(strength) * mv.SECTORS[k]
                              + np.sqrt(1-strength) * mv.SECTORS[1-k]) for k in (0, 1)]
            banks = {}
            for hand in ("X", "Y"):
                effects = analyzers(*axes, hand)
                probabilities = [[mv.probability(op @ start @ op.conj().T, e) for e in effects] for op in ops]
                banks[hand] = histogram(rng, probabilities)
            result[f"{mode}_{phase}"] = banks
    return result
