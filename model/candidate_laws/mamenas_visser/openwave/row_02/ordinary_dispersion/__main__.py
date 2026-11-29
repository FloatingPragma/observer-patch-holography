"""Read a freely formed marker after native bookings using two charge receivers."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.clock_readout import angle_read, material_hand
from model.candidate_laws.mamenas_visser.openwave.row_02.acquisition import histogram
from model.candidate_laws.mamenas_visser.openwave.row_02.recoil_interference.measure import (
    FORMATION, recovered, sphere, translated,
)

HERE = Path(__file__).resolve().parent
N = 2**22
FAMILY = 2**20
STOPS = (0, 1, 4, 8, 16, 32)
DELTA = math.sqrt(math.log(2*FAMILY/.01)/(2*N))
SPECTRA = (5-math.sqrt(5), 6., 5+math.sqrt(5))


def charge_read(rng, p):
    # On independent copies the SWAP sign with a uniformly mixed clear triplet
    # gives P(-) = (1-Tr[rho P0]/3)/2, irrespective of orbital polarization.
    return {"scanned_sector_one": rng.binomial(N, p).tolist(),
            "scanned_swap_minus": rng.binomial(N, (2+p)/6).tolist()}


def operators():
    incidence = np.zeros((12, 12))
    for i, j in law.LABELLING:
        v = np.eye(12)[i] - np.eye(12)[j]
        incidence += np.outer(v, v)
    return np.eye(12)-incidence/60, np.linalg.eigh(incidence)


def calendar(start, tape):
    result = start.copy()
    for i, j, _, _ in tape:
        result[i] = result[j] = (result[i] + result[j])/2
    return result


def acquire():
    raw = (sphere.HERE/"formation.json.gz").read_bytes()
    assert hashlib.sha256(raw).hexdigest() == FORMATION
    archive = json.loads(gzip.decompress(raw))
    P, _ = operators()
    stations = []
    for seed in (289721, 289727):
        rng = np.random.default_rng(seed)
        cal = charge_read(rng, np.array([0., 1.]))
        # Two independent calibrations use the same observer tick throughout.
        optical = {}
        for name, obs in (("X", math.cos(.5)), ("Y", math.sin(.5))):
            optical[name] = histogram(rng, [(1+obs)/2, (1-obs)/2], N)
        cells = []
        for region in archive["levels"].values():
            for cell in region["cells"]:
                word = sphere.clock.rest.sphere.first_word(cell)
                if sum(word) != 1:
                    continue
                port, ring, stocks = recovered(cell)
                edge = tuple(sorted(ring[:2]))
                tape = sphere.clock.rest.sphere.steps(cell)
                p0 = np.eye(12)[port]
                p_ring = np.zeros(12)
                p_ring[ring] = .2
                bases = translated(stocks)
                winding = {}
                for sign in (-1, 1):
                    wave = np.exp(2j*math.pi*sign*np.arange(5)/5)/math.sqrt(5)
                    field = wave @ bases
                    shifted = np.roll(wave, -1) @ bases
                    phase = np.vdot(field, shifted)
                    winding[str(sign)] = histogram(rng, [(1+phase.imag)/2, (1-phase.imag)/2], N)
                settings = {}
                for name, init in (("local", p0), ("positive", p_ring), ("negative", p_ring)):
                    settings[name] = {str(t): charge_read(rng, np.linalg.matrix_power(P,t) @ init)
                                      for t in STOPS}
                # On localized sharp-sector input each retained contact returns a
                # mixture of sharp charge locations on the closed single-mark cell.
                # The signed cyclic translation has zero diagonal in that space.
                phase_stops = {}
                for t in STOPS:
                    on_ring = (np.linalg.matrix_power(P,t) @ p0)[ring].sum()
                    phase_stops[str(t)] = histogram(rng, [on_ring/2, on_ring/2, 1-on_ring], N)
                # The ordinary fresh-comparison service commits each delivered
                # sector at its original address throughout the posted word.
                settings["ordinary_fresh"] = {str(t): charge_read(rng, p0) for t in STOPS}
                peer_word = [p["peer_sector"] for p in cell["peers"]]
                full = np.array(word+peer_word, float)
                without = full.copy()
                without[port] = 0
                gateway = {}
                for name, start in (("original", full), ("removed", without)):
                    gateway[name] = {str(t): charge_read(rng, calendar(start,tape[:t]))
                                     for t in (0, 30, len(tape))}
                gap = material_hand(edge, 1, math.sqrt(2), 1, rng, N)
                cells.append({"source": [cell["level"], cell["cell"], port], "ring": ring,
                              "marked_gap_banks": gap, "winding": winding, "local_phase_stops": phase_stops,
                              "cell_stops": settings, "gateway_stops": gateway})
        assert len(cells) == 18
        stations.append({"seed": seed, "receiver_calibration": cal, "oscillator": optical,
                         "cells": cells})
    return {"formation_sha256": FORMATION, "starts_per_address_and_reader": N, "stations": stations}


def estimates(bank, cal):
    lo, hi = np.array(cal["scanned_swap_minus"])/N
    measured = np.array(bank["scanned_swap_minus"])/N
    # On the simultaneous calibration event, forward interpolation has error
    # at most 2*DELTA since the two calibration weights sum to one.
    estimate = (measured-lo)/(hi-lo)
    return np.array(bank["scanned_sector_one"])/N, estimate



def summarize(receipt):
    P, (values, modes) = operators()
    summary = {"largest_sector_swap_disagreement": 0., "largest_reversed_winding_contrast": 0.,
               "largest_gateway_transport_disagreement": 0., "optical_spacing_envelope": [1., 0.],
               "largest_local_signed_phase": 0., "held_mode_residual": 0., "predicted_decay_per_offer": (1-np.array(SPECTRA)/60).tolist()}
    for lab in receipt["stations"]:
        cal = lab["receiver_calibration"]
        optical = angle_read(lab["oscillator"], FAMILY)
        for cell in lab["cells"]:
            gap = sorted(abs(x) for x in angle_read(cell["marked_gap_banks"], FAMILY))
            env = summary["optical_spacing_envelope"]
            env[:] = [min(env[0],gap[0]/optical[1]), max(env[1],gap[1]/optical[0])]
            pos = cell["source"][-1]
            for t in STOPS:
                plus, minus, _ = cell["local_phase_stops"][str(t)]["draws"]
                signed_phase = abs(plus-minus)/N
                assert signed_phase <= 2*DELTA
                summary["largest_local_signed_phase"] = max(summary["largest_local_signed_phase"],signed_phase)
                obs = {}
                for arm, banks in cell["cell_stops"].items():
                    direct, swap = estimates(banks[str(t)], cal)
                    source = np.eye(12)[pos] if arm in ("local","ordinary_fresh") else np.zeros(12)
                    if arm in ("positive","negative"):
                        source[cell["ring"]] = .2
                    predicted = source if arm == "ordinary_fresh" else np.linalg.matrix_power(P,t) @ source
                    assert np.max(abs(direct-predicted)) <= DELTA
                    # Forward-calibration test avoids dividing a noisy near-zero numerator.
                    swap_prob = np.array(banks[str(t)]["scanned_swap_minus"])/N
                    observed_standards = np.array(cal["scanned_swap_minus"])/N
                    assert np.max(abs(swap_prob-((1-predicted)*observed_standards[0]
                                                 +predicted*observed_standards[1]))) <= 2*DELTA
                    summary["largest_sector_swap_disagreement"] = max(summary["largest_sector_swap_disagreement"],
                                                                        float(max(abs(direct-swap))))
                    obs[arm] = direct, swap
                for j in range(2):
                    diff = np.max(abs(obs["positive"][j]-obs["negative"][j]))
                    summary["largest_reversed_winding_contrast"] = max(summary["largest_reversed_winding_contrast"],float(diff))
                if t in (8,16,32):
                    for spec in SPECTRA:
                        basis = modes[:,np.isclose(values,spec)]
                        h = basis @ basis[pos]
                        h /= np.max(abs(h))
                        expectation = (1-spec/60)**t*h[pos]
                        for readings in obs["local"]:
                            error = abs(readings @ h - expectation)
                            summary["held_mode_residual"] = max(summary["held_mode_residual"],float(error))
            for t in (0,30,84):
                a = estimates(cell["gateway_stops"]["original"][str(t)], cal)
                b = estimates(cell["gateway_stops"]["removed"][str(t)], cal)
                diff = max(abs((a[0]-b[0])-(a[1]-b[1])))
                summary["largest_gateway_transport_disagreement"] = max(summary["largest_gateway_transport_disagreement"],float(diff))
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = acquire()
    path = HERE/"counts.json.gz"
    if args.write:
        path.write_bytes(gzip.compress(json.dumps(result, sort_keys=True).encode(), mtime=0))
    else:
        assert result == json.loads(gzip.decompress(path.read_bytes()))
    print(json.dumps(summarize(result), indent=2))
