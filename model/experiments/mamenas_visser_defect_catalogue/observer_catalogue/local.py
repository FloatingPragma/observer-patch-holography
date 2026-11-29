"""Locate an anonymous single-port departure from measured uniform reference material."""
from itertools import product

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import rotations
from model.experiments.mamenas_visser.__main__ import rank_one
from ..particle_search.observer_histories import BOOKING_SHOTS, EDGES, swap_counts

SEAMS = tuple(law.LABELLING)
SHOTS = 262_144
RESOLUTION = .08
ALPHA = .005  # The other half of the joint error budget is used by the coincidence survey.
METHODS = ("port purity", "seam contrast")


def full_word(states, rng):
    return "".join(str(int(rng.random() < law.probability(rho, law.SECTORS[1]))) for rho in states)


def service(states, count, rng, *, erase=False):
    """Run the registered two local channels and retain the actual SWAP bookings."""
    frames = [np.eye(6, dtype=complex) for _ in states]
    history = []
    for _ in range(count):
        index = int(rng.integers(len(EDGES)))
        a, b = EDGES[index]
        aa, bb, ab = swap_counts(states[a], states[b], rng, BOOKING_SHOTS)
        history.append([index, aa, bb, ab])
        phi = np.clip(2 * (aa + bb - 2 * ab) / BOOKING_SHOTS, 0, 2)
        gates = law.seam_kraus((a, b), np.sqrt(phi))
        for p in (a, b):
            frames[p] = sum(gates) @ frames[p]
            states[p] = law.channel(gates, states[p])
            if erase:
                states[p] = sum(law.probability(states[p], block) * block / 3 for block in law.SECTORS)
    return history, frames


def snapshot(states, reference, rng):
    return {"reference_word": full_word(reference, rng), "word": full_word(states, rng),
            "reference_plus_aa_bb_ab": [swap_counts(reference[a], reference[b], rng, SHOTS) for a, b in SEAMS],
            "plus_aa_bb_ab": [swap_counts(states[a], states[b], rng, SHOTS) for a, b in SEAMS]}


def locate(panel, method, comparisons, shots=SHOTS):
    """The decoder sees an independent source-off word and terminal detector counts."""
    baseline, word = panel["reference_word"], panel["word"]
    if len(set(baseline)) != 1 or len(word) != 12 or len(baseline) != 12:
        raise ValueError("this survey requires a calibrated uniform twelve-port reference")
    b = int(baseline[0])
    changed = {p for p in range(12) if word[p] != baseline[p]}
    counts = np.asarray(panel["plus_aa_bb_ab"])
    reference_counts = np.asarray(panel["reference_plus_aa_bb_ab"])
    log = np.log(2 * comparisons / ALPHA)
    weights = np.array([2, 2, -4])
    phi = counts @ weights / shots
    reference_phi = reference_counts @ weights / shots
    incident = np.array([[p in edge for edge in SEAMS] for p in range(12)])
    phi_radius = np.sqrt(12 * log / shots)
    pooled, baseline_pooled = np.zeros(12), np.zeros(12)
    for edge, row, ref in zip(SEAMS, counts, reference_counts, strict=True):
        pooled[list(edge)] += row[:2]
        baseline_pooled[list(edge)] += ref[:2]
    baseline_t = 2 * baseline_pooled / (5 * shots) - 1
    if (np.any(baseline_t + np.sqrt(2 * log / (5 * shots)) > 1 / 3 + RESOLUTION)
            or np.any(reference_phi + phi_radius > RESOLUTION)):
        return {"entry": "unresolved reference material"}
    if method == METHODS[0]:
        delta = 2 * (pooled - baseline_pooled) / (5 * shots)
        radius = np.sqrt(4 * log / (5 * shots))
        strong = set(np.flatnonzero(delta - radius > RESOLUTION))
        weak = set(np.flatnonzero(delta + radius >= RESOLUTION)) - strong
        candidates = strong | changed
        resolved = len(candidates) <= 1 and not (weak - changed)
    elif method == METHODS[1]:
        excess = phi - reference_phi
        radius = np.sqrt(24 * log / shots)
        strong = excess - radius > RESOLUTION
        weak = excess + radius >= RESOLUTION
        candidates = {p for p in range(12) if np.array_equal(incident[p], strong)}
        resolved = np.array_equal(strong, weak) and (len(candidates) == 1 or not weak.any())
        resolved = resolved and (not changed or candidates == changed)
    else:
        raise ValueError("unknown single-port survey")
    if not resolved:
        return {"entry": "unresolved at survey resolution", "changed_sector_ports": sorted(map(int, changed))}
    if not candidates:
        return {"entry": "uniform at survey resolution"}
    port = int(next(iter(candidates)))
    entry = ("sector excess" if b == 0 else "sector vacancy") if changed else "within-sector excitation"
    # The five incident seam estimates are independent for this fixed port.
    # Simultaneous all-port bounds also cover the port selected by either reader.
    mean = float(phi[incident[port]].mean())
    half = phi_radius / np.sqrt(5)
    return {"entry": entry, "port": port, "sector_change": int(word[port]) - b,
            "mean_incident_mismatch": round(mean, 8),
            "incident_interval": [float(np.floor((mean - half) * 1e6) / 1e6),
                                  float(np.ceil((mean + half) * 1e6) / 1e6)]}


def material(background, recipe):
    off = law.SECTORS[background] / 3
    other = 1 - background
    x, y = np.eye(3)[:2]
    circular = rank_one((x + 1j * y) / np.sqrt(2), sector=background)
    if recipe == "opposite uniform":
        return law.SECTORS[other] / 3
    if recipe == "opposite pure":
        return rank_one(x, sector=other)
    if recipe in ("within pure", "internal erasure"):
        return circular
    if recipe == "within planar mixture":
        return (circular + circular.conj()) / 2
    if recipe == "at resolution":
        weight = np.sqrt(3 * RESOLUTION / 2)
        return (1 - weight) * off + weight * circular
    if recipe == "source off":
        return off
    raise ValueError("unknown material")


def run(rng):
    recipes = list(product((0, 1), ("source off", "opposite uniform", "opposite pure",
                                     "within pure", "within planar mixture", "at resolution")))
    recipes.append((0, "internal erasure"))
    # Reference calibration, target-minus-reference comparisons and all possible selected port means.
    comparisons = len(recipes) * 2 * 2 * (2 * (12 + 30) + 12)
    archives, key = {}, {}
    for i, index in enumerate(rng.permutation(len(recipes))):
        b, recipe = recipes[index]
        lot = f"S{i+1:02}"
        port = int(rng.integers(12))
        key[lot] = {"background": b, "source": recipe, "port_in_common_chart": port}
        archives[lot] = {}
        for method in METHODS:
            chart = list(rotations()[rng.integers(len(rotations()))])
            reference = [law.SECTORS[b] / 3 for _ in range(12)]
            states = reference.copy()
            states[chart[port]] = material(b, recipe)
            start = snapshot(states, reference, rng)
            bookings, _ = service(states, 150, rng, erase=recipe == "internal erasure")
            end = snapshot(states, reference, rng)
            archives[lot][method] = {"chart": chart, "bookings": bookings, "panels": [start, end]}
    return {"shots": SHOTS, "resolution": RESOLUTION, "comparisons": comparisons,
            "ordered_seams": EDGES, "survey_seams": SEAMS, "booking_shots": BOOKING_SHOTS,
            "archives": archives, "source_key": key}


def read_archives(data):
    findings = {}
    for lot, labs in data["archives"].items():
        findings[lot] = {}
        for method, lab in labs.items():
            readings = []
            for panel in lab["panels"]:
                reading = locate(panel, method, data["comparisons"], data["shots"])
                if "port" in reading:
                    reading["port_in_common_chart"] = lab["chart"].index(reading["port"])
                readings.append(reading)
            findings[lot][method] = readings
    return findings
