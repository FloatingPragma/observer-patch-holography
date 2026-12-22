"""Compare a signed cyclic impulse, its displacement and phase on identical formed material."""
import argparse
import gzip
from hashlib import sha256
from itertools import pairwise
import json
import math
from pathlib import Path

import numpy as np

from ...clock_readout import angle_read, signed_error
from ...row_20.comparison_green.instrument import one_contact
from ...row_21.radar_frames.rail import pass_word
from ..charged_recoil.__main__ import FOURIER
from ..recoil_interference.measure import FORMATION, recovered, sphere, translated

HERE = Path(__file__).resolve().parent
SHOTS = 2**24
CAL = 2**22
FAMILY = 2**19
SEEDS = (985951, 985963)
STOPS = (0, 1, 2, 3)
K = np.arange(5)
GRATING = np.exp(4j*np.pi*K/5)
ENERGY = (1-np.cos(2*np.pi*K/5))/2
JOINT = ((np.ones((5, 5))-2*np.eye(5))/math.sqrt(5)) @ FOURIER.conj()
APERTURE = FOURIER[:, [4, 1]] @ FOURIER[:, [4, 1]].conj().T
SOURCE = APERTURE[:, 0]
ACCEPT = float(np.vdot(SOURCE, SOURCE).real)
MIX = .8*np.eye(5) + .1*np.roll(np.eye(5), 1, axis=0) + .1*np.roll(np.eye(5), -1, axis=0)


def counts(rng, probabilities, starts=SHOTS):
    p = np.asarray(probabilities, dtype=float).ravel()
    assert p.min() >= -1e-12 and abs(p.sum()-1) < 1e-12
    weights = np.round(p.clip(0)*1e13).astype(np.int64)
    weights[weights.argmax()] += 10**13 - weights.sum()
    return rng.multinomial(starts, weights/1e13).tolist()


def xy(rng, phasor):
    return {name: {"draws": counts(rng, [(1+value)/2, (1-value)/2], CAL)}
            for name, value in (("X", phasor.real), ("Y", phasor.imag))}


def clock(rng):
    return {str(t): xy(rng, np.exp(.5j*t)) for t in STOPS}


def rod(rng, ring):
    seams = set(sphere.clock.rest.law.LABELLING)
    rows = []
    for a, b in pairwise(ring+ring[:1]):
        assert tuple(sorted((a, b))) in seams
        for origin, target in ((a, b), (b, a)):
            for cut in (False, True):
                bits = rng.integers(0, 2, 128)
                challenge = bits.copy()
                private = rng.integers(0, 2, 128)
                accepted = np.ones(128, dtype=bool)
                out = pass_word(bits, accepted, (0, 1), rng, cut=cut, raw=True)
                bits ^= private
                back = pass_word(bits, accepted, (1, 0), rng, cut=cut, raw=True)
                tags = np.where(accepted, bits ^ challenge, 2)
                table = np.bincount(3*private + tags, minlength=6).reshape(2, 3)
                if cut:
                    assert not accepted.any()
                else:
                    assert accepted.any() and np.array_equal(tags[accepted], private[accepted])
                rows.append({"edge": [origin, target], "cut": cut, "epochs": [0, 1, 2],
                             "private_by_reply": table.tolist(), "rails": [out, back]})
    return rows


def bank(rng, joint, enrolled):
    # Collect separate terminal cohorts starting before the aperture. Both
    # include every pointer outcome and a common refusal bin.
    physical = counts(rng, np.r_[1-enrolled, abs(joint.T).ravel()**2])
    pointer_mass = (abs(joint)**2).sum(axis=0)
    harmonic = (GRATING[:, None]*abs(joint)**2).sum(axis=0)
    phase = {}
    for name, part in (("X", harmonic.real), ("Y", harmonic.imag)):
        probabilities = np.column_stack(((pointer_mass+part)/2, (pointer_mass-part)/2))
        phase[name] = counts(rng, np.r_[1-enrolled, probabilities.ravel()])
    return {"sector": physical, "phase": phase}


def impulse(rng, initial, enrolled, coupled=True):
    instrument = JOINT if coupled else np.broadcast_to(np.eye(1, 5), (5, 5))
    # Use independently prepared material and probe Fourier spectrometers.
    output = FOURIER.conj().T @ (initial[:, None]*instrument)
    return counts(rng, np.r_[1-enrolled, abs(output.T).ravel()**2])


def acquire():
    raw = (sphere.HERE/"formation.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == FORMATION
    archive = json.loads(gzip.decompress(raw))
    stocks = []
    for level, region in archive["levels"].items():
        for cell in region["cells"]:
            if sum(sphere.clock.rest.sphere.first_word(cell)) == 1:
                port, ring, materials = recovered(cell)
                for a, b in pairwise(ring+ring[:1]):
                    edge = tuple(sorted((a, b)))
                    for i, j, location in ((0, 1, 1), (1, 0, 2)):
                        retained = one_contact(edge, i, j, "retained")
                        ordinary = one_contact(edge, i, j, "delivered")
                        np.testing.assert_allclose(retained[:, 1:3], .25, atol=1e-12, rtol=0)
                        np.testing.assert_allclose(ordinary[:, location], .5, atol=1e-12, rtol=0)
                orbit = translated(materials)
                np.testing.assert_allclose(orbit @ orbit.conj().T, np.eye(5),
                                           atol=1e-12, rtol=0)
                stocks.append(([level, cell["cell"], port], ring, materials))
    assert len(stocks) == 18
    stations = []
    coherent = SOURCE[:, None]*JOINT
    # Check the exact impulse transfer independently of the displacement assay.
    for initial, expected in ((SOURCE, {1, 4}), (FOURIER[:, 0], {0})):
        output = FOURIER.conj().T @ (initial[:, None]*JOINT)
        for m, r in np.ndindex(output.shape):
            if (m+r) % 5 not in expected:
                assert abs(output[m, r]) < 1e-13
    for seed in SEEDS:
        reference, momentum, terminal = [np.random.default_rng(s)
                                         for s in np.random.SeedSequence(seed).spawn(3)]
        station = {"seed": seed, "clock": clock(reference), "cells": []}
        for origin, ring, material in stocks:
            data = {"source": origin, "ring": ring, "rod": rod(reference, ring),
                    "source_orbitals_sha256": sha256(
                        np.round(material, 13).astype("<f8").tobytes()).hexdigest(),
                    "phase_calibration": [xy(reference, z) for z in GRATING],
                    "impulse": {"standard": impulse(momentum, FOURIER[:, 0], 1.),
                                "same_source": impulse(momentum, SOURCE, ACCEPT),
                                "cut": impulse(momentum, SOURCE, ACCEPT, False)},
                    "detectors": {}}
            for arm in ("posted", "retained", "coherent", "cut", "localized"):
                for t in STOPS:
                    if arm == "localized":
                        law = np.eye(5)[0, :, None]*JOINT
                        enrolled = 1.
                    elif arm == "retained":
                        p = np.linalg.matrix_power(MIX, t) @ abs(coherent)**2
                        law, enrolled = np.sqrt(p), ACCEPT
                    elif arm == "coherent":
                        comparison = (FOURIER * np.exp(-1j*ENERGY*t)) @ FOURIER.conj().T
                        law, enrolled = comparison @ coherent, ACCEPT
                    elif arm == "cut":
                        law = SOURCE[:, None]*np.eye(1, 5)
                        enrolled = ACCEPT
                    else:
                        law, enrolled = coherent, ACCEPT
                    data["detectors"][f"{arm}/{t}"] = bank(terminal, law, enrolled)
            station["cells"].append(data)
        stations.append(station)
    return {"formation_sha256": FORMATION, "launches_per_setting": SHOTS,
            "calibration_launches": CAL, "family": FAMILY, "stations": stations}


def conditional(row, instrument, r):
    if instrument == "sector":
        bins = row["sector"][1+5*r:1+5*(r+1)]
        return np.dot(bins, GRATING)/sum(bins), [sum(bins)]*2
    components = [row["phase"][name][1+2*r:1+2*(r+1)] for name in ("X", "Y")]
    n = [sum(pair) for pair in components]
    return complex(*((pair[0]-pair[1])/s for pair, s in zip(components, n, strict=True))), n


def summarize(record):
    displacement = math.tau*2/5
    report = {"sources": 18, "native_phase_upper_rad": 0., "native_signed_displacement_upper_edges": 0.,
              "native_largest_signed_displacement_edges": 0., "coherent_signed_displacement_lower_edges_at_tick3": 10.,
              "largest_unadjusted_reader_difference_edges": 0., "clock_rad_per_tick_envelope": [10., 0.],
              "joint_impulse_admissions": 0, "opposite_impulses": {}, "rod_correct": 0, "rod_erasures_uncut": 0,
              "rod_incorrect": 0, "phase_reference_max_quadrature_error": 0.}
    for lab in record["stations"]:
        for t in STOPS[1:]:
            lo, hi = [x/t for x in angle_read(lab["clock"][str(t)], FAMILY)]
            assert lo < .5 < hi
            env = report["clock_rad_per_tick_envelope"]
            env[:] = [min(env[0], lo), max(env[1], hi)]
        for source in lab["cells"]:
            for rod_read in source["rod"]:
                tab = np.asarray(rod_read["private_by_reply"])
                assert tab.sum() == 128
                assert not tab[0, 1] and not tab[1, 0]
                if rod_read["cut"]:
                    assert tab[:, 2].sum() == 128
                else:
                    report["rod_erasures_uncut"] += int(tab[:, 2].sum())
                    report["rod_correct"] += int(tab[0, 0] + tab[1, 1])
            for j, calibration in enumerate(source["phase_calibration"]):
                for name, expected in (("X", GRATING[j].real), ("Y", GRATING[j].imag)):
                    a, b = calibration[name]["draws"]
                    residual = abs((a-b)/(a+b) - expected)
                    assert residual < signed_error(a+b, FAMILY)
                    report["phase_reference_max_quadrature_error"] = max(
                        report["phase_reference_max_quadrature_error"], residual)
            for name, read in source["impulse"].items():
                assert sum(read) == SHOTS
                sector = np.array(read[1:]).reshape(5, 5)
                permitted = {0} if name == "standard" else {1, 4}
                assert all((r+m) % 5 in permitted or not sector[r, m]
                           for r, m in np.ndindex(sector.shape))
                if name == "cut":
                    assert not sector[1:].any()
                if name == "same_source":
                    report["joint_impulse_admissions"] += int(sector.sum())
                    for r in K:
                        k = int((2-r) % 5-2)
                        key = str(k)
                        report["opposite_impulses"][key] = report["opposite_impulses"].get(key, 0) + int(sector[r].sum())
            for label, row in source["detectors"].items():
                arm, stop = label.split("/")
                t = int(stop)
                active = [0] if arm == "cut" else K
                for raw in [row["sector"], *row["phase"].values()]:
                    assert sum(raw) == SHOTS
                    if arm == "localized":
                        assert raw[0] == 0
                for r in active:
                    positions, errors = {}, {}
                    predicted = (.8 + .2*math.cos(4*math.pi/5))**t/2 if arm == "retained" else .5
                    k = (-r) % 5
                    drift = t*(ENERGY[(1+k) % 5]-ENERGY[(4+k) % 5])
                    expected = predicted * np.exp(1j*drift) if arm == "coherent" else predicted
                    if arm == "localized":
                        expected = 1.
                    for reader in ("sector", "phase"):
                        z, denominators = conditional(row, reader, r)
                        error = math.hypot(*(signed_error(n, FAMILY) for n in denominators))
                        # Include the independent phase-scale calibration in reader B.
                        if reader == "phase":
                            error += math.sqrt(2)*signed_error(CAL, FAMILY)
                        assert abs(z-expected) <= error
                        assert abs(z) > error
                        theta = float(np.angle(z))
                        radius = math.asin(error/abs(z))
                        positions[reader] = theta / displacement
                        errors[reader] = radius / displacement
                        if arm in ("posted", "retained"):
                            report["native_phase_upper_rad"] = max(report["native_phase_upper_rad"],
                                                                    abs(theta)+radius)
                            report["native_signed_displacement_upper_edges"] = max(
                                report["native_signed_displacement_upper_edges"], abs(theta/displacement)+radius/displacement)
                            report["native_largest_signed_displacement_edges"] = max(
                                report["native_largest_signed_displacement_edges"], abs(theta/displacement))
                        if arm == "coherent" and t == 3 and r in (1, 4):
                            assert (1 if r == 4 else -1)*theta > radius
                            report["coherent_signed_displacement_lower_edges_at_tick3"] = min(
                                report["coherent_signed_displacement_lower_edges_at_tick3"], abs(theta/displacement)-radius/displacement)
                    gap = abs(positions["sector"] - positions["phase"])
                    assert gap <= errors["sector"] + errors["phase"]
                    report["largest_unadjusted_reader_difference_edges"] = max(
                        report["largest_unadjusted_reader_difference_edges"], gap)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    arg = parser.parse_args()
    record = acquire()
    report = summarize(record)
    path = HERE/"records.json.gz"
    summary = HERE/"results.json"
    if arg.write:
        path.write_bytes(gzip.compress(json.dumps(record, separators=(",", ":"),
                                                  allow_nan=False).encode(), mtime=0))
        summary.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    else:
        assert record == json.loads(gzip.decompress(path.read_bytes())), "original-start replay"
        assert report == json.loads(summary.read_bytes()), "summary replay"
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
