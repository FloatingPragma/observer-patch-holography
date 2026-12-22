"""Find a correlated set of ports and test its coherence using joined local records."""
from itertools import combinations

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import rotations
from .local import BOOKING_SHOTS, EDGES, full_word, service

PAIRS = tuple(combinations(range(12), 2))
SHOTS = 8192
ALPHA = .005
OMEGA = np.exp(2j * np.pi / 3)
FOURIER = OMEGA ** np.outer(np.arange(3), np.arange(3)) / np.sqrt(3)


def reference_axes(bookings, sectors=None):
    """Set every terminal analyzer from the public bookings and its supplied launch axes."""
    sectors = [0] * 12 if sectors is None else sectors
    axes = [np.eye(3, dtype=complex) for _ in range(12)]
    for index, aa, bb, ab in bookings:
        edge = EDGES[index]
        phi = np.clip(2 * (aa + bb - 2 * ab) / BOOKING_SHOTS, 0, 2)
        gate = law.seam_unitary(law.cell_seam_terms(edge), np.sqrt(phi))
        for port in edge:
            block = slice(3 * sectors[port], 3 * sectors[port] + 3)
            axes[port] = gate[block, block] @ axes[port]
    return axes


def pattern_probabilities(overlaps, phase, visibility):
    """Born distribution in arbitrary local bases on the enrolled qutrits."""
    columns = np.ones((1, 3), dtype=complex)
    for matrix in overlaps:
        columns = (columns[:, None, :] * matrix[None, :, :]).reshape(-1, 3)
    coherent = abs(columns @ (OMEGA ** (phase * np.arange(3)))) ** 2 / 3
    diagonal = np.sum(abs(columns) ** 2, axis=1) / 3
    p = visibility * coherent + (1 - visibility) * diagonal
    if abs(p.sum() - 1) > 1e-10:
        raise ArithmeticError("local outcome probabilities lost normalization")
    return p / p.sum()


def detector_words(enrolled, prepared_axes, measured_axes, basis, phase, visibility, rng):
    # Ports outside the preparation are independent uniform triplets.
    words = rng.integers(3, size=(SHOTS, 12), dtype=np.int8)
    if enrolled:
        overlaps = [(measured_axes[p] @ basis).conj().T @ prepared_axes[p] for p in enrolled]
        p = pattern_probabilities(overlaps, phase, visibility)
        samples = rng.choice(len(p), size=SHOTS, p=p)
        powers = 3 ** np.arange(len(enrolled) - 1, -1, -1)
        words[:, enrolled] = (samples[:, None] // powers) % 3
    return words


def pair_agreements(words):
    return [int(np.count_nonzero((words[:, a] == words[:, b]) & (words[:, a] >= 0) & (words[:, a] < 3)))
            for a, b in PAIRS]


def find_support(counts, total, radius):
    high = {edge for edge, hits in zip(PAIRS, counts, strict=True) if hits / total - radius > 2 / 3}
    low = {edge for edge, hits in zip(PAIRS, counts, strict=True) if hits / total + radius < 2 / 3}
    if len(high) + len(low) != len(PAIRS):
        return "unresolved", []
    ports = sorted({p for edge in high for p in edge})
    if set(combinations(ports, 2)) != high:
        return "outside the single-group survey", []
    return ("aligned ports" if ports else "no resolved group"), ports


def phase_counts(words, ports):
    subset = words[:, ports]
    valid = ((subset >= 0) & (subset < 3)).all(axis=1)
    totals = subset[valid].sum(axis=1) % 3
    return np.bincount(totals, minlength=3).tolist() + [int((~valid).sum())]


def held_counts(z_words, f_words, ports, rng):
    selected = z_words[:, ports]
    aligned = ((selected == selected[:, :1]).all(axis=1) &
               (selected[:, 0] >= 0) & (selected[:, 0] < 3))
    counts = phase_counts(f_words, ports)
    shuffled = f_words.copy()
    shuffled[:, ports[0]] = rng.permutation(shuffled[:, ports[0]])
    return {"ports": ports, "z_all_equal": int(aligned.sum()), "fourier_0_1_2_other": counts,
            "after_shuffling_one_trial_list": phase_counts(shuffled, ports)}


def certify(lab, radius):
    total = lab["shots_per_bank"]
    entry, ports = find_support(lab["discovery_pair_matches"], total, radius)
    out = {"entry": entry, "ports_in_common_chart": sorted(lab["chart"].index(p) for p in ports)}
    if not ports:
        return out
    held = lab["held"]
    if held["ports"] != ports or sum(held["fourier_0_1_2_other"]) != total:
        raise ValueError("held histories do not match the enrolled support or trial count")
    pz = held["z_all_equal"] / total
    bounds = []
    for count in held["fourier_0_1_2_other"][:3]:
        pf = count / total
        lo = max(0., pz + pf - 1 - 2 * radius)
        hi = min(1., min(pz, pf) + radius)
        bounds.append([float(np.floor(lo * 1e6) / 1e6), float(np.ceil(hi * 1e6) / 1e6)])
    phases = [s for s, (lo, _) in enumerate(bounds) if lo > 1 / 3]
    return {**out, "entry": "genuine joint entanglement" if phases else "aligned ports, coherence unresolved",
            "certified_phases": phases, "fidelity_intervals": bounds}


def run(rng):
    # A fresh discovery bank chooses the support before either witness bank is read.
    configs = [(k, k % 3, 1., "coherent") for k in range(2, 13)]
    configs.extend([(0, 0, 0., "independent uniform"), (3, 0, 0., "matching classical labels"),
                    (3, 2, .4, "partial coherence"), (3, 0, 1., "unread internal measurement")])
    comparisons = len(configs) * 2 * (len(PAIRS) + 4)
    radius = float(np.sqrt(np.log(2 * comparisons / ALPHA) / (2 * SHOTS)))
    archives, key = {}, {}
    for i, idx in enumerate(rng.permutation(len(configs))):
        k, phase, visibility, recipe = configs[idx]
        lot = f"G{i+1:02}"
        common = sorted(map(int, rng.choice(12, size=k, replace=False)))
        key[lot] = {"source": recipe, "ports_in_common_chart": common, "prepared_phase": phase}
        archives[lot] = []
        for _ in range(2):
            chart = list(rotations()[rng.integers(len(rotations()))])
            actual = sorted(chart[p] for p in common)
            marginals = [law.SECTORS[0] / 3 for _ in range(12)]
            bookings, frames = service(marginals, 37, rng)
            analyzers = reference_axes(bookings)
            effective = visibility
            if recipe == "unread internal measurement" and any(set(actual).intersection(EDGES[row[0]]) for row in bookings):
                # Dephasing either end in its transported Z frame kills the off-diagonal branches
                # on the first contact with the group. Apply the same rule at every serviced port.
                effective = 0.
            prepared_axes = [f[:3, :3] for f in frames]
            banks = [detector_words(actual, prepared_axes, analyzers, basis, phase, effective, rng)
                     for basis in (np.eye(3), np.eye(3), FOURIER)]
            discovery, held_z, held_f = banks
            matches = pair_agreements(discovery)
            _, ports = find_support(matches, SHOTS, radius)
            archives[lot].append({"chart": chart, "bookings": bookings, "sector_word": full_word(marginals, rng),
                                  "shots_per_bank": SHOTS, "discovery_pair_matches": matches,
                                  "held": held_counts(held_z, held_f, ports, rng) if ports else None,
                                  "first_three_words_per_bank": [w[:3].tolist() for w in banks]})
    return {"ordered_pairs": PAIRS, "comparisons": comparisons, "radius": radius, "archives": archives, "source_key": key}
