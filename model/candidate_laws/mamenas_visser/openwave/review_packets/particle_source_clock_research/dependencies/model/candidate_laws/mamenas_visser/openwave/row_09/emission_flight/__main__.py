"""Send the actual neutral source output through the native port circuit."""
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import angle_read, run_cli, signed_error
from ...row_02.acquisition import analyzers, histogram, projector
from ...row_30.native_record.routing import evolve, route
from ..native_energy_transfer.__main__ import EDGE, references
from .source import ordinary_receivers, source_and_split


SHOTS = 2**34
SEEDS = (923481, 923493)
LIMIT = 4096


def flight_coin(setting):
    (vectors, energies), _ = references()[0]
    blank, lower, upper = vectors.T
    rails = np.column_stack([(lower + upper) / math.sqrt(2), (lower - upper) / math.sqrt(2)])
    turn = sum(law.seam_kraus(EDGE, setting))
    blank_phase = np.vdot(blank, turn @ blank)
    coin = (rails.conj().T @ turn @ rails) / blank_phase
    phases = [-np.angle(np.vdot(ray, turn @ ray) / blank_phase) for ray in (lower, upper)]
    if not np.allclose(coin.conj().T @ coin, np.eye(2), atol=1e-13, rtol=0):
        raise ArithmeticError("The delivered turn leaks outside the moving code")
    return coin, phases, float(energies[1])


def calibrate(setting, rng):
    (rays, _), _ = references()[0]
    blank = rays[:, 0]
    standards = []
    for ray in rays[:, 1:].T:
        incoming = projector((blank + ray) / math.sqrt(2))
        outgoing = law.channel(law.seam_kraus(EDGE, setting), incoming)
        banks = {axis: histogram(rng, [law.probability(outgoing, effect)
                                       for effect in analyzers(blank, ray, axis)], SHOTS)
                 for axis in ("X", "Y")}
        lo, hi = angle_read(banks, LIMIT)
        standards.append({"frequency_interval": [-hi, -lo], "banks": banks})
    return standards


def frequency_interval(panels, winding, nsites, wire, emission, clock):
    phase_bounds = np.mean([s["frequency_interval"] for s in clock], axis=0)
    middle = float(np.mean(phase_bounds))
    width = float((phase_bounds[1] - phase_bounds[0]) / 2)
    measured, errors = [], []
    for bank in panels:
        if bank["winding"] == winding:
            gain = emission * (wire/4)**bank["stop"] / math.sqrt(nsites)
            xy = [(bank[a][0] - bank[a][1]) / SHOTS for a in ("X", "Y")]
            measured.append(complex(*xy) / gain)
            errors.append(math.sqrt(2) * signed_error(SHOTS, LIMIT) / gain)
    z0, z1, z2 = measured
    den = 2 * np.exp(-1j * middle) * z1
    if abs(den) <= 1e-12:
        return None
    cosine = float(((z2 + np.exp(-2j*middle)*z0) / den).real)
    allowance = (errors[0] + 2*errors[1] + errors[2] + 4*width) / abs(den)
    lo, hi = max(-1., cosine - allowance), min(1., cosine + allowance)
    if lo > hi:
        raise ArithmeticError("Temporal records exclude any real two-band phase")
    return [float(phase_bounds[0] - math.acos(lo)), float(phase_bounds[1] - math.acos(hi))]


def bank_law(material, field, wire, stop, winding, quadrature):
    n = len(field)
    test = np.exp(2j * np.pi * winding * np.arange(n) / n) / math.sqrt(n)
    # Fourier projection onto the original lower excited ray at every receiving owner.
    amplitude = np.vdot(test, field.sum(axis=1) / math.sqrt(2))
    moving, parked = np.real(np.diag(material))
    survived_wire = wire ** stop
    marked_weight = float(np.vdot(field, field).real)
    signal = survived_wire * material[0, 1] * amplitude
    total_projected = survived_wire * (parked + moving * abs(amplitude)**2)
    contrast = 2 * (signal.real if quadrature == "X" else signal.imag)
    accepted_other = survived_wire * moving * (marked_weight - abs(amplitude)**2)
    timed_out = 0.
    divider_rejected = 0.
    for _ in range(stop):
        # The incoming divider admits one half of a mark amplitude; the bypass is blank.
        divider_rejected += .75 * moving
        timed_out += (1 - wire) * (parked + .25 * moving)
        divider_rejected += wire * .25 * .75 * moving
        moving *= wire / 16
        parked *= wire
    probabilities = [(total_projected + contrast)/2, (total_projected - contrast)/2,
                     accepted_other, divider_rejected, timed_out, 1 - np.trace(material).real]
    return probabilities, amplitude


def study(guide, setting, preparation, read_path, clock, rng):
    n = len(guide["cells"])
    coin, phases, rest_gap = flight_coin(setting)
    offset = sum(phases) / 2
    half_split = (phases[1] - phases[0]) / 2
    wire = math.exp(guide["primitives"] * math.log1p(-2**-20))
    emitted, material, sign_bank = source_and_split(preparation, read_path)
    field = np.zeros((n, 2), complex)
    field[0] = 1 / math.sqrt(2)
    panels = []
    signals = {w: [] for w in (0, 1, -1)}
    position = []
    for stop in range(3):
        conditional = field / (.25**stop)
        position.append({"stop": stop, "unconditional_moving_weight_at_owner":
                         (material[0, 0].real * wire**stop * np.sum(abs(field)**2, axis=1)).tolist(),
                         "moving_landed_clock_energy_given_admission":
                         (float(rest_gap * (np.sum(abs(conditional.sum(axis=1))**2)/2
                                            + np.sum(abs(conditional[:, 0]-conditional[:, 1])**2)))
                          if emitted > 1e-12 else None)})
        for winding in signals:
            banks = {}
            for axis in ("X", "Y"):
                probabilities, amplitude = bank_law(material, field, wire, stop, winding, axis)
                bank = histogram(rng, probabilities, SHOTS)
                banks[axis] = bank["draws"]
                contrast = (banks[axis][0] - banks[axis][1])/SHOTS
                if abs(contrast - (probabilities[0] - probabilities[1])) > signed_error(SHOTS, LIMIT):
                    raise ArithmeticError("Observed quadrature outside its simultaneous allowance")
            signals[winding].append(amplitude * math.sqrt(n) / (.25**stop))
            panels.append({"stop": stop, "winding": winding, "X": banks["X"], "Y": banks["Y"],
                           "X_Y_per_start": [2*wire**stop*float((material[0,1]*amplitude).real),
                                             2*wire**stop*float((material[0,1]*amplitude).imag)]})
        if stop < 2:
            field = evolve(field, coin, guide)
    spectrum = []
    for winding, (z0, z1, z2) in signals.items():
        q = 2 * math.pi * winding / n
        c = math.cos(half_split) * math.cos(q)
        envelope = math.acos(np.clip(c, -1., 1.))
        polynomial = z2 - 2*np.exp(-1j*offset)*c*z1 + np.exp(-2j*offset)*z0
        if abs(polynomial) > 1e-12 or abs(z1 - np.exp(-1j*phases[0])*math.cos(q)) > 1e-12:
            raise ArithmeticError("Port-array quadratures reject the two registered phase branches")
        if emitted > 1e-12 and not read_path:
            measured = frequency_interval(panels, winding, n, wire, emitted, clock)
            if measured is None or not measured[0] <= offset-envelope <= measured[1]:
                raise ArithmeticError("Laboratory band disagrees with the measured phase")
            spectrum.append({"winding": winding, "wave_number": q, "clock_offset": offset,
                             "envelope_phase": envelope, "lower_lab_frequency": offset - envelope,
                             "upper_lab_frequency": offset + envelope, "lower_lab_interval_99": measured,
                             "lower_lab_squared_minus_rest_squared": (offset-envelope)**2 - phases[0]**2})
    return {"cells": guide["board"].cells, "size": n, "rest_turn": setting,
            "preparation": preparation, "recorded_path": read_path, "emitted_fraction": emitted,
            "source_and_split": sign_bank, "wire_completion": wire, "initial_lab_frequencies": phases,
            "spectrum": spectrum, "positions": position, "quadrature_banks": panels}


def run():
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        calibration_rng = np.random.default_rng(seed + 100003)
        clocks = {setting: calibrate(setting, calibration_rng) for setting in (0., math.sqrt(2))}
        panels = [study(route(level), setting, "hot", False, clock, rng)
                  for level in range(3) for setting, clock in clocks.items()]
        panels.extend(study(route(0), math.sqrt(2), prep, read, clocks[math.sqrt(2)], rng)
                      for prep, read in (("hot", True), ("cold", False), ("separate_delivery", False)))
        labs.append({"seed": seed, "clock_seed": seed + 100003, "idle_clock": clocks[0.],
                     "active_clock": clocks[math.sqrt(2)], "panels": panels})
    return {"schema": "oph.mv.same-product-flight.v1", "shots_per_bank": SHOTS,
            "bank_outcomes": ["plus", "minus", "accepted orthogonal", "divider refusal",
                              "wire timeout", "no emission"],
            "signed_radius_99": signed_error(SHOTS, LIMIT), "ordinary_control": ordinary_receivers(),
            "summary": "A neutral released product has different propagation frequencies at the two flight settings.",
            "labs": labs}


if __name__ == "__main__":
    run_cli(Path(__file__), run)
