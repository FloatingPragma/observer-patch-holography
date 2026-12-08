"""Weigh an arbitrary four-word source at one finite release using one charge receiver."""

import argparse
from fractions import Fraction as Q
import json

import numpy as np
import sympy as sp

from . import chamber_calibration, coherent, measure, parity_balance, ramsey, remote_fringe, source_patch


ACTION = Q(1, 128)
SEED = 26080417
OUTPUT = measure.HERE / "finite-balance.json"


def encoder(sites, words, parities):
    """Five settings followed by a uniform sign mask and three-position cycle."""
    identity = sp.eye(4)
    home = identity[:, 0] * identity[0, :]
    birth = sites.index(measure.BIRTH)
    marker = identity[:, birth] * identity[birth, :]
    swaps = {j: coherent.full_neutral_swap(words, sites[0], sites[j]) for j in range(1, 4)}
    settings = [identity, swaps[birth]]
    for j, odd in enumerate(parities, 1):
        # A quarter turn under 8 I_active + Q_odd acts by -i on odd
        # and by 1 on every other eigenword (the active load phase is exp(-4 pi i)).
        phase = identity.copy()
        phase[j, j] = sp.I
        quarter_turn = identity - (1 + sp.I)*odd
        settings.append(swaps[birth]*quarter_turn*phase)
    # Each full neutral swap runs on an enrolled spoke. Two of them cycle the
    # three positions outside the birth marker and leave the marker fixed.
    left, right = [j for j in range(1, 4) if j != birth]
    cycle = swaps[left]*swaps[right]
    masks = [sp.diag(*(1 if (k & j).bit_count() % 2 == 0 else -1 for j in range(4)))
             for k in range(4)]
    averages = [cycle**i * mask for i in range(3) for mask in masks]
    effects = [marker, home, *parities]
    # Work with a wholly unspecified release/receiver effect on the input
    # code. Terms outside that code during release are unrestricted.
    detector = sp.Matrix(4, 4, sp.symbols("m:16"))
    averaged = sum((u.H*detector*u for u in averages), sp.zeros(4))/len(averages)
    hit = detector[birth, birth]
    rest = (sp.trace(detector)-hit)/3
    for gate, target in zip(settings, effects, strict=True):
        if ((gate.H*gate).applyfunc(sp.expand) != identity or
                (gate.H*averaged*gate - rest*identity - (hit-rest)*target).applyfunc(sp.expand)
                != sp.zeros(4)):
            raise ArithmeticError("The randomized encoder did not isolate the requested population")
    return settings, averages


def count_error(n, cap, systematic):
    # Bernstein with x=8 gives simultaneous failure probability <=14 exp(-8).
    return remote_fringe.sqrt_upper(16*cap/n) + Q(16, 3*n) + systematic + Q(1, 2**52)


def read_energy(counts, n, cap, systematic):
    """Use only the two calibration counts and the five anonymously prepared banks."""
    if (type(n) is not int or n <= 0 or len(counts) != 7 or
            any(type(k) is not int or not 0 <= k <= n for k in counts)):
        raise ValueError("The two calibrations and five readings require complete binary banks")
    if not 0 < cap <= 1 or systematic < 0:
        raise ValueError("Invalid probability cap or systematic uncertainty")
    delta = count_error(n, cap, systematic)
    rest, marker, *readings = [Q(k, n) for k in counts]
    gap = marker-rest
    if gap <= 2*delta:
        raise ValueError("The two finite calibration banks do not resolve the marker")
    weights = [(p-rest)/gap for p in readings]
    error = 2*delta/gap
    if any(w < -error or w > 1+error for w in weights):
        raise ValueError("A held count is incompatible with the calibrated family")
    # Projection onto [0,1] cannot increase the error of a population estimate.
    birth, home, *odds = [min(1, max(0, w)) for w in weights]
    energy = Q(171, 2)-33*birth-home+sum(odds)
    return energy, 37*error


def experiment(sharp, birth, cap, n, rng, encoded, truth, stock_only):
    centers = [p for p, _ in sharp]
    if any(not 0 < p-e <= p+e < cap for p, e in sharp):
        raise ArithmeticError("A sharp calibration falls outside the declared probability domain")
    marker = centers[birth]
    rest = (sum(centers)-marker)/3
    rest_error = sum(e for j, (_, e) in enumerate(sharp) if j != birth)/3
    marker_error = sharp[birth][1]
    systematic = max(rest_error, marker_error)
    # For any density, r = (1-w)*rest + w*marker: both the cap and the largest
    # endpoint uncertainty transfer to every possible anonymous bank.
    probabilities = [rest, marker, *(sum(q*p for q, p in zip(pop, centers, strict=True))
                                      for pop in encoded)]
    counts = [int(rng.binomial(n, float(p))) for p in probabilities]
    value, radius = read_energy(counts, n, cap, systematic)
    delta = count_error(n, cap, systematic)
    min_observed_gap = marker-rest-marker_error-rest_error-2*delta
    if min_observed_gap <= 2*delta:
        raise ArithmeticError("The calibrated endpoints do not certify a finite inversion")
    worst_radius = 74*delta/min_observed_gap
    if not value-radius <= truth <= value+radius < stock_only or worst_radius >= Q(1, 4):
        raise ArithmeticError("The finite charge measurement did not resolve the held coherence")
    return dict(shots_per_bank=n, probability_cap=str(cap),
                sharp_probability_bounds=[ramsey.enclosure(p-e, p+e, 10**15) for p, e in sharp],
                arrivals=counts, other=[n-k for k in counts],
                inferred_energy=ramsey.enclosure(value-radius, value+radius),
                all_inputs_error_upper=ramsey.enclosure(0, worst_radius)[1])


def run():
    if not __debug__:
        raise RuntimeError("The native swap and parity verifiers require unoptimized Python")
    graph, variants, receivers = source_patch.load_sources()
    sites, words, parities, material = parity_balance.instruments(graph, variants)
    settings, averages = encoder(sites, words, parities)
    receiver = receivers[0]
    birth = sites.index(measure.BIRTH)
    # Held preparation: two coherently split sources, randomly mixed in a 2:1 ratio.
    first = sp.Matrix([1, 1, 1, sp.I])/2
    second = sp.Matrix([1, 1, sp.I, sp.I])/2
    held = (2*first*first.H + second*second.H)/3
    # Generate the remote banks from all twelve control settings. The decoder
    # does not see the local mask, the permutation, the neutral word or its parity.
    encoded = []
    for gate in settings:
        rotated = gate*held*gate.H
        mixed = sum((u*rotated*u.H for u in averages), sp.zeros(4))/len(averages)
        if mixed.applyfunc(sp.expand) != sp.diag(*(sp.expand(x) for x in mixed.diagonal())):
            raise ArithmeticError("Unrecorded encoder controls left a coherent off-diagonal")
        encoded.append([Q(sp.expand(mixed[j, j])) for j in range(4)])
    rng = np.random.default_rng(SEED)
    truth = Q(sp.trace(material*held))
    stock_only = Q(sp.trace(material*sp.diag(*held.diagonal())))
    acts = measure.generator(graph)
    sharp = [remote_fringe.sharp_port(acts, w, receiver, ACTION) for w in words]
    full = experiment(sharp, birth, Q(1, 65000), 2**56, rng, encoded, truth, stock_only)
    booked = experiment(chamber_calibration.sharp_banks(graph, words, receiver),
                        birth, Q(3, 50), 2**28, rng, encoded, truth, stock_only)
    return dict(release=measure.RELEASE, run=measure.RUN, camera_sha256=source_patch.CAMERA_SHA256,
                manifest_sha256=measure.MANIFEST, receiver=receiver, neutral_sites=sites,
                full_release=dict(common_action=str(ACTION), **full),
                six_booked_contacts=dict(common_action=str(chamber_calibration.ACTION), **booked),
                electric_gain=0, controller_settings=len(averages), seed=SEED,
                order=["uniform_rest_calibration", "birth_calibration", "birth", "home",
                       *(f"odd_{site}" for site in sites[1:])],
                held_words=[[str(x) for x in v] for v in (first, second)], mixing_weights=["2/3", "1/3"],
                independent_original_energy=str(truth), dephased_energy=str(stock_only))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    payload = (json.dumps(run(), indent=2, allow_nan=False)+"\n").encode()
    if args.verify:
        if OUTPUT.read_bytes() != payload:
            raise SystemExit("The finite randomized weighing differs from its receipt")
    else:
        OUTPUT.write_bytes(payload)
