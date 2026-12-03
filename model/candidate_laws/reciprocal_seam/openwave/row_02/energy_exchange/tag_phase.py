"""Read the phase of the same sharp charge against identified observer references."""

import argparse
from cmath import phase
from fractions import Fraction
import json
from math import asin, log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import KAPPA, VACANT, WEAK_DOWN
from ....electric import CHARGE_THIRDS, ElectricField, flux_after
from ...row_09.field_source_threshold import closed_loop
from .staged_echo import CLOCK, HERE, RECEIVER, SOURCE, decode_clock, form, staged_columns


RECEIPT = HERE / "tag-phase.json"
SHOTS = 1 << 20
EXPOSURE = pi / 96
STOPS = (0, 1, 2, 5)
PANELS = (("matching", "closed"), ("full", "closed"), ("closed", "full"),
          ("full", "matching"), ("full", "full"), ("closed", "closed"))


def chamber(contacts):
    """Full one-load blank Hamiltonian of the enrolled chamber contacts."""
    generator = np.zeros((12, 12))
    for a, b in contacts:
        generator[a, a] += KAPPA + .5
        generator[b, b] += KAPPA + .5
        generator[a, b] -= .5
        generator[b, a] -= .5
    return generator


def clock_words():
    edges = closed_loop(CLOCK)
    clock = ElectricField(edges, dict.fromkeys(edges, 1), faces=[CLOCK])
    raw = {}
    magnetic = Fraction(0)
    for appointment in range(max(STOPS) + 1):
        if appointment in STOPS:
            word = [str(clock.read(*edges[0])), str(magnetic)]
            raw[appointment] = (word, decode_clock(word))
        before = clock.read(*edges[0])
        clock.step()
        magnetic = 3 * (clock.read(*edges[0]) - before)
    return raw


def staged_weights():
    edges, initial, born = form(0)
    weights = {}
    for (_, _, home, peer, flux), coefficient in staged_columns().items():
        field = ElectricField(edges, {**initial, (SOURCE, RECEIVER): flux})
        stocks = {**born, SOURCE: home, RECEIVER: peer}
        assert all(field.enclosed([a]) == CHARGE_THIRDS[s] for a, s in stocks.items())
        owner, = [a for a in (SOURCE, RECEIVER) if stocks[a] == WEAK_DOWN]
        assert flux_after(home, peer, WEAK_DOWN, VACANT, flux) == 0
        weights[owner] = float(abs(coefficient) ** 2)
    assert weights == {RECEIVER: .5, SOURCE: .5}
    return weights


def uniform_guide_comparison():
    """Interfere equal-charge site alternatives after a stationary blank hold."""
    matching = [(port, port + 1) for port in range(0, 12, 2)]
    assert set(matching) <= {tuple(sorted(edge)) for edge in CELL_SEAMS}
    contacts = {"closed": [], "matching": matching, "full": CELL_SEAMS}
    hamiltonians = {name: chamber(edges) for name, edges in contacts.items()}
    for generator in hamiltonians.values():
        spectrum = np.linalg.eigvalsh(generator)
        assert spectrum.min() >= -1e-12 and spectrum.max() <= 45
    uniform = np.ones(12) / sqrt(12)
    custody = staged_weights()
    clock = clock_words()
    rng = np.random.default_rng(2026120374)
    banks = 2 * len(STOPS) * len(PANELS)
    epsilon = sqrt(log(2 * banks / .01) / (2 * SHOTS))
    radius = 2 * sqrt(2) * epsilon
    results = {}
    for source, peer in PANELS:
        reads = []
        for stop in STOPS:
            word, reading = clock[stop]
            duration = reading * EXPOSURE
            amplitudes = []
            for site, guide in ((SOURCE, source), (RECEIVER, peer)):
                evolved = expm(-1j * duration * hamiltonians[guide]) @ uniform
                overlap = np.vdot(uniform, evolved)
                assert np.linalg.norm(evolved - overlap * uniform) < 2e-13
                amplitudes.append(custody[site] * overlap)
            a, b = amplitudes
            # W-adjoint blank probability at two terminal analyzer phases.
            probabilities = np.array([abs(a + b) ** 2, abs(a - 1j * b) ** 2])
            common = np.exp(-1j * 17 * duration)
            np.testing.assert_allclose(probabilities,
                                       [abs(common * a + common * b) ** 2,
                                        abs(common * a - 1j * common * b) ** 2], atol=2e-13)
            clicks = rng.binomial(SHOTS, probabilities.clip(0., 1.))
            contrast = complex(*(2 * clicks / SHOTS - 1))
            assert abs(contrast) > radius
            reads.append({"clock_word": word, "clock_reading": reading,
                          "blank_counts_XY": clicks.tolist(), "angle": phase(contrast),
                          "angle_halfwidth": asin(radius / abs(contrast))})
        first, second = reads[:2]
        dt = (second["clock_reading"] - first["clock_reading"]) * EXPOSURE
        rate = phase(np.exp(1j * (second["angle"] - first["angle"]))) / dt
        halfwidth = (first["angle_halfwidth"] + second["angle_halfwidth"]) / dt
        assert abs(rate) + halfwidth < pi / dt
        for held in reads[2:]:
            elapsed = (held["clock_reading"] - first["clock_reading"]) * EXPOSURE
            residual = phase(np.exp(1j * (held["angle"] - first["angle"] - rate * elapsed)))
            assert abs(residual) <= held["angle_halfwidth"] + first["angle_halfwidth"] + halfwidth * elapsed
            held["reserved_angle_residual"] = residual
        expected = KAPPA * (len(contacts[source]) - len(contacts[peer])) / 6
        assert abs(expected - rate) <= halfwidth
        results[f"{source}/{peer}"] = {"readings": reads, "estimated_angular_rate": rate,
                                      "simultaneous_99pc_rate_halfwidth": halfwidth}
    return {"source_and_receiver": [SOURCE, RECEIVER], "perfect_matching": matching,
            "seed": 2026120374, "shots_per_quadrature_conditional_on_tag": SHOTS,
            "formation_coin": 0, "one_clock_appointment_guide_exposure": "pi / 96",
            "rate_window": "Registered guide spectra lie in [0,45]. Absolute guide rate differences "
                           "are below the adjacent-read alias limit of 96 radians per guide exposure.",
            "clock_protocol": "A disjoint field face advances once per declared guide appointment.",
            "analyzer_protocol": "Commissioned coherent source/receiver stage and uniform orbital at either "
                                 "site. The chamber contacts stay fixed during the blank hold. "
                                 "The inverse orbital preparation and electric stage erase the path at readout.",
            "clock_and_click_bounds": {"banks": banks, "click_halfwidth": epsilon},
            "panels_source_vs_receiver": results}


def study(archive=None):
    from .orbital_charge_phase import orbital_study
    from .quiet_charge_phase import quiet_study

    quiet, orbital = quiet_study(), orbital_study(archive)
    camera_sha = "b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4"
    assert quiet["camera_sha256"] == orbital["source"]["camera_sha256"] == camera_sha
    assert quiet["manifest_sha256"] == orbital["source"]["manifest_sha256"]
    return {"quiet_repairs": quiet, "point_launch_orbital_phase": orbital,
            "uniform_guide_comparison": uniform_guide_comparison()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--archive", help="Optional electric-release observations directory")
    args = parser.parse_args()
    encoded = json.dumps(study(args.archive), indent=2) + "\n"
    if args.verify:
        stored = json.loads(RECEIPT.read_bytes())
        # LAPACK eigenvectors and propagated angles can vary at roundoff.
        def equivalent(a, b):
            if isinstance(a, float):
                return isinstance(b, (int, float)) and abs(a - b) <= 1e-10
            if isinstance(a, dict):
                return isinstance(b, dict) and a.keys() == b.keys() and all(equivalent(a[k], b[k]) for k in a)
            if isinstance(a, list):
                return isinstance(b, list) and len(a) == len(b) and all(equivalent(x, y) for x, y in zip(a, b))
            return a == b

        if not equivalent(json.loads(encoded), stored):
            raise ValueError("Charge-phase acquisition differs from the stored counts or comparisons")
        print("Verified dark Ramsey, orbital and guide-reference acquisitions.")
    else:
        print(encoded, end="")
