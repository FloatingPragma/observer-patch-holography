"""Weigh every density matrix on the four tagged words with neutral stock and seam parity."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.linalg import expm

from ...receipts import matches
from . import measure, source_patch
from .coherent import receiver_effects


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "parity-balance.json"
SHOTS = 2**20
SEED = 202612082653
EPSILON = sp.Rational(1, 448)


def instruments(graph, variants):
    sites = [measure.PARTNER, *sorted(graph[measure.PARTNER])]
    words = [variants["park"], *(variants[str(site)] for site in sites[1:])]
    basis = sp.eye(4)
    occupations = [basis[:, j] * basis[:, j].T for j in range(4)]
    parities = []
    for leaf in range(1, 4):
        # Both endpoints read a native full swap. On each word the seam
        # contains neutral stock and vacancy, or two vacancies. No electric
        # increment, change of herald or unregistered pointer is suppressed.
        swap = sp.zeros(4)
        for j, (positions, field) in enumerate(words):
            source, dest = sites[0], sites[leaf]
            old = {home: label for label, home in enumerate(positions, 1)}
            a, b = sorted((source, dest))
            stored = {(u, v): value for u, v, value in field}.get((a, b), 0)
            incoming = stored if source == a else -stored
            term = measure.swap_term(old.get(source, 0), old.get(dest, 0), incoming)
            assert term.flux == incoming and term.amplitude == 1
            moved = tuple(dest if u == source else source if u == dest else u for u in positions)
            swap[words.index((moved, field)), j] = 1
        parities.append((basis - swap) / 2)

    birth = sites.index(measure.BIRTH)
    measured = 171*basis/2 - 33*occupations[birth] - occupations[0] + sum(parities, sp.zeros(4))
    # Independently compress every bond of the full dressed material generator.
    # Taking its expectation on a word-supported preparation requires no
    # assumption that a subsequent free release preserves these four words.
    acts = measure.generator(graph)
    columns = [measure.propagate(acts, {word: sp.S.One}, 0) for word in words]
    material = sp.Matrix([[col.get(word, 0) for col in columns] for word in words])
    assert material == measured
    return sites, words, parities, material


def estimate(counts, birth):
    stock, odds = counts["neutral_location"], counts["odd_exchange"]
    if (len(stock) != 4 or len(odds) != 3 or sum(stock) != SHOTS
            or any(type(n) is not int or not 0 <= n <= SHOTS for n in stock + odds)):
        raise ValueError("Invalid local stock or parity counts")
    return (sp.Rational(171, 2)
            + sp.Rational(sum(odds) - 33*stock[birth] - stock[0], SHOTS))


def interval(center, error):
    return [math.nextafter(float(center-error), -math.inf), math.nextafter(float(center+error), math.inf)]


def check_preparation(parities, target):
    # Each pulse sees a load contrast only on the two words with the neutral
    # on that seam. The other two words have two vacant ends. Stock-selective
    # phase settings at the four owners are commissioned controls.
    state = np.array([1., 0., 0., 0.], dtype=complex)
    phases = np.zeros(4)
    for leaf, (odd, remaining) in enumerate(zip(parities, (6, 5, 4), strict=True), 1):
        load = np.zeros(4)
        load[[0, leaf]] = 8
        angle = 2*np.arcsin(1/np.sqrt(remaining))
        local = np.diag(load) + np.array(odd, dtype=float)
        state = expm(-1j*angle*local) @ state
        phases[0] -= 8.5*angle
        phases[leaf] = phases[0] + np.pi/2
    corrected = np.exp(-1j*phases)*state
    assert np.max(np.abs(corrected - np.asarray(target, dtype=float).ravel())) < 1e-13


def run():
    if not __debug__:
        raise RuntimeError("Run unoptimized Python to verify the four-word weighing")
    graph, variants, targets = source_patch.load_sources()
    sites, words, parities, material = instruments(graph, variants)
    birth = sites.index(measure.BIRTH)
    # Equal populations in all three preparations. Positivity gives
    # sum_j |rho_0j| <= sqrt(3*p0*(1-p0)) <= sqrt(3)/2. These phases attain
    # both extrema, even allowing arbitrary density matrices at any populations.
    amplitudes = sp.Matrix([sp.sqrt(2)/2, *([sp.sqrt(6)/6]*3)])
    check_preparation(parities, amplitudes)
    populations = [a**2 for a in amplitudes]
    dephased = sp.diag(*populations)
    opposite = amplitudes.copy()
    opposite[0] *= -1
    states = {"aligned": amplitudes*amplitudes.T, "reversed": opposite*opposite.T,
              "which_location_recorded": dephased}
    effects = receiver_effects(measure.generator(graph), words, targets[1:], 0)
    qa, qb = (effects[t] for t in targets[1:])
    assert qa[0] == qb[0] == sp.eye(4)/4 and qa[1] == qb[1]
    remote = 4*(qa[2] - qb[2])
    assert remote == sp.diag(*[sp.Rational(-95,16) + (sp.Rational(187,8) if u == measure.BIRTH else 0)
                                for u in sites])
    diagonal_only = sp.trace(dephased*material)
    # Hoeffding on two location marginals and three parity probabilities in
    # each of three panels. Location counts can be correlated within a panel.
    roundoff = sp.Rational(1, 2**48)
    assert 2*SHOTS*(EPSILON-roundoff)**2 > 10 and 30 / sp.Rational(5,2)**10 < sp.Rational(1,100)
    allowance = 37*EPSILON
    rng = np.random.default_rng(SEED)
    panels = {}
    for name, state in states.items():
        truth = sp.simplify(sp.trace(state*material))
        signals = [sp.simplify(sp.trace(state*reader)) for reader in parities]
        location_parameters = [float(p) for p in populations]
        # The multinomial uses the residual probability for its last category.
        used = list(map(sp.Rational, location_parameters[:-1]))
        used.append(1-sum(used))
        assert all(abs(q-p) < roundoff for q, p in zip(used, populations, strict=True))
        assert all(abs(sp.Rational(float(p))-p) < roundoff for p in signals)
        counts = {"neutral_location": rng.multinomial(SHOTS, location_parameters).tolist(),
                  "odd_exchange": [int(rng.binomial(SHOTS, float(p))) for p in signals]}
        value = estimate(counts, birth)
        low, high = value - allowance, value + allowance
        assert low <= truth <= high
        # A diagonal-only observer infers 86-33*p_birth from the same
        # location counts. Subtracting cancels that uncertain marginal.
        contrast = value - (86 - 33*sp.Rational(counts["neutral_location"][birth], SHOTS))
        absence = bool(contrast - 4*EPSILON <= 0 <= contrast + 4*EPSILON)
        assert absence == (name == "which_location_recorded")
        assert sp.trace(state*remote) == -sp.Rational(49,24)
        panels[name] = {"odd_probabilities": list(map(str, signals)), "counts": counts,
                        "full_material_energy": str(truth), "inferred_contact_units": float(value),
                        "simultaneous_99_interval": interval(value, allowance),
                        "contrast_to_stock_only_interval": interval(contrast, 4*EPSILON)}
    assert sp.simplify(sp.trace((states["reversed"] - states["aligned"])*material)) == sp.sqrt(3)
    return {"release": measure.RELEASE, "run": measure.RUN, "manifest_sha256": measure.MANIFEST,
            "camera_sha256": source_patch.CAMERA_SHA256, "neutral_owners": sites,
            "parity_seams": [[sites[0], site] for site in sites[1:]],
            "remote_receivers": targets[1:], "remote_short_release_ratio_g0": "-49/24",
            "probabilities_in_owner_order": list(map(str, populations)), "diagonal_only_energy": str(diagonal_only),
            "preparation": "Three booked neutral exchanges plus stock-conditioned phase settings; reverse the parked sign, or retain an orthogonal neutral-location record.",
            "shots_per_bank": SHOTS, "seed": SEED, "simultaneous_probability_allowance": str(EPSILON),
            "simultaneous_energy_allowance": str(allowance),
            "maximal_same_population_energy_difference": "sqrt(3)", "panels": panels}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        if not matches(RECEIPT, result):
            raise SystemExit("Local parity weighing differs from its retained record")
    else:
        RECEIPT.write_bytes((json.dumps(result, indent=2) + "\n").encode())
    print({k: p["simultaneous_99_interval"] for k, p in result["panels"].items()})
