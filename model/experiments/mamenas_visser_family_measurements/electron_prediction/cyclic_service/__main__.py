"""A muon-anchored mass run with detector-selected family roles and two held momenta."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from model.candidate_laws.interval_echo.clock import material_replay
from model.executable_model import federation
from model.experiments.interval_echo_clock.publication import SCHEDULE
from model.experiments.mamenas_visser_family_measurements.rest_mass.__main__ import (
    finite_gap,
    pulse_speed,
    wavelength,
    returning_wave,
)
from . import detectors as instrument

HERE = Path(__file__).resolve().parent
FAMILY = HERE.parents[1]
CENSUS = FAMILY / "sphere_effort/bookings.json"
MESHES = (32, 64)
TIMES = (1, 64)
SHOTS = 2**38
SEED = 8139593
MUON_MEV = 105.6583755
MUON_STANDARD_UNCERTAINTY = 0.0000023
RADIUS = np.sqrt(2 * np.log(2 * 8192 / 0.01) / SHOTS)


def interfere(a, b, rng):
    """A and B are returned amplitudes, all refused or orthogonal outcomes are retained."""
    coherence = a * np.conj(b)
    success = (abs(a) ** 2 + abs(b) ** 2) / 2
    hits = []
    for v in (coherence.real, coherence.imag):
        p = np.maximum([(success + v) / 2, (success - v) / 2, 1 - success], 0.0)
        hits.append(rng.multinomial(SHOTS, p / sum(p)).tolist())
    vec = (np.asarray(hits)[:, 0] - np.asarray(hits)[:, 1]) / SHOTS
    radius = float(np.arcsin(np.sqrt(2) * RADIUS / np.linalg.norm(vec)))
    return {
        "positive_negative_refused_X_Y": hits,
        "phase": float(np.arctan2(vec[1], vec[0])),
        "phase_radius": radius,
    }


def unwrapped(banks):
    start, end = banks
    first = start["phase"] / TIMES[0]
    k = round((TIMES[1] * first - end["phase"]) / (2 * np.pi))
    current = (end["phase"] + 2 * np.pi * k) / TIMES[1]
    first_radius = start["phase_radius"] / TIMES[0]
    radius = end["phase_radius"] / TIMES[1]
    if (
        abs(current - first) > first_radius + radius
        or 2 * (radius + first_radius) > 2 * np.pi / TIMES[1]
    ):
        raise ArithmeticError(
            "The short clock read cannot distinguish the long-time winding"
        )
    return {
        "value": current,
        "interval": [current - radius, current + radius],
        "whole_turns": k,
        "records": banks,
    }


def occupied_amplitude(z, q, n):
    coin = np.diag([z, z.conjugate()]) / abs(z)
    pair = returning_wave(coin, q, True)
    values, vectors = np.linalg.eig(pair)
    spin = vectors[:, np.argmin(np.angle(values))]
    return abs(z) ** n * np.vdot(spin, np.linalg.matrix_power(pair, n // 2) @ spin)


def spectroscopy(z, mesh, rng):
    standing = unwrapped([interfere(1, z ** (mesh * t), rng) for t in TIMES])
    moving = []
    for winding in (1, 2):
        signed = wavelength(32 * mesh, winding, rng)
        q = 2 * np.pi * signed["winding"] / (32 * mesh)
        shifts = unwrapped(
            [
                interfere(z ** (mesh * t), occupied_amplitude(z, q, mesh * t), rng)
                for t in TIMES
            ]
        )
        lo, hi = shifts["interval"]
        if not (-mesh * q <= hi and lo <= mesh * q):
            raise ArithmeticError("Recoil outside finite mass branch")
        moving.append(
            {
                "ruler": signed,
                "beat": shifts,
                "mass": mesh * finite_gap(q, shifts["value"] / mesh),
                "interval": [
                    mesh * finite_gap(q, hi / mesh),
                    mesh * finite_gap(q, lo / mesh),
                ],
            }
        )
    return {"standing": standing, "moving": moving}


def spin_charge(z, mesh, rng):
    # A tag-independent supplied charged spinor. A loop winds both ways around
    # the same calibrated flux. The spin commutator rotates about two spatial axes.
    identity = np.eye(2, dtype=complex)
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    spin = (-1j * X) @ (-1j * Y) @ (1j * X) @ (1j * Y)
    spin_amplitude = np.vdot(identity[:, 0], spin @ identity[:, 0])
    pulse = z**mesh
    rows = {}
    for q in (-1, 0, 1):
        plus = interfere(pulse * np.exp(1j * q * np.pi / 3), pulse, rng)
        minus = interfere(pulse * np.exp(-1j * q * np.pi / 3), pulse, rng)
        rows[str(q)] = {
            "charge": (plus["phase"] - minus["phase"]) / (2 * np.pi / 3),
            "charge_radius": (plus["phase_radius"] + minus["phase_radius"])
            / (2 * np.pi / 3),
            "clockwise": plus,
            "anticlockwise": minus,
        }
    rows["spatial_spinor"] = interfere(pulse * spin_amplitude, pulse, rng)
    rows["scalar_control"] = interfere(pulse, pulse, rng)
    return rows


def calibration(readings, roles, reference):
    if roles is None:
        return None
    low, mid, high = roles

    def estimate(v, interval):
        return {
            "MeV_c2": MUON_MEV * v / reference["mass"],
            "counting_interval": [
                MUON_MEV * interval[0] / reference["interval"][1],
                MUON_MEV * interval[1] / reference["interval"][0],
            ],
        }

    rows = {}
    for label, tag in (("stable", low), ("middle", mid), ("upper", high)):
        line = readings[tag]
        rows[label] = {
            "tag": tag,
            "recoil": [estimate(m["mass"], m["interval"]) for m in line["moving"]],
            "standing": estimate(
                line["standing"]["value"], line["standing"]["interval"]
            ),
        }
    if readings[mid]["moving"][0] is reference:
        rows["middle"]["recoil"][0] = {
            "MeV_c2": MUON_MEV,
            "counting_interval": [MUON_MEV, MUON_MEV],
        }
    return rows


def idle_phase_control(gate, amplitudes, mesh, rngs):
    axis = instrument.Rotation.from_matrix(gate).as_rotvec()
    axis /= np.linalg.norm(axis)
    reference = np.vdot(axis, gate @ axis)
    base = instrument.Rotation.from_matrix(gate).magnitude()
    rows = []
    for delay in (0.0, 0.1):
        pilot = reference * np.exp(1j * delay)
        p = abs(amplitudes) ** 2
        host = 1 + p * (pilot - 1)
        upper = 1 + p * (np.exp(1j * (delay - base)) - 1)
        energy = mesh * np.angle(host / upper)
        rows.append(
            {
                "active_arm_phase": delay,
                "pilot_labs": [interfere(pilot, 1, rng) for rng in rngs],
                "tag_host_referenced_energy": energy.tolist(),
                "light_and_upper_to_middle": (energy[[1, 0]] / energy[2]).tolist(),
                "minimum_circular_survival_long": float(
                    min(abs(upper) ** (2 * mesh * TIMES[-1]))
                ),
            }
        )
    return rows


def appointments():
    out = []
    for seed in (31, 2026112301):
        rec = material_replay(federation(0), 3 * SCHEDULE, seed=seed)
        bits = [int(e["tick"]) for e in rec["local_events"]]
        if sum(bits) != rec["reunion"]["traveller"]:
            raise ValueError("Clock disagreement")
        out.append(bits)
    return out


def run():
    raw = CENSUS.read_bytes()
    geometries = instrument.sphere_sources(json.loads(raw))
    build = np.random.default_rng(SEED)
    rngs = [np.random.default_rng(k) for k in np.random.SeedSequence(SEED + 1).spawn(2)]
    stocks = {str(n): instrument.book(np.sqrt(2.0) / n, build) for n in MESHES}
    clocks = appointments()
    runs = {}
    for label, geometry in geometries.items():
        amp, selector_stock = instrument.selector(geometry["phase"], build)
        setting = {"geometry": geometry, "selector_stock": selector_stock, "meshes": {}}
        for mesh in MESHES:
            gate = instrument.gate(stocks[str(mesh)]["contrast"])
            z = instrument.returns(amp, gate)
            times = instrument.bath(z, mesh)
            labs = []
            for bits, rng in zip(clocks, rngs, strict=True):
                # Detector counts produce the role assignment, before unit conversion.
                roles = instrument.daughter_reader(times, rng)
                lines = [spectroscopy(v, mesh, rng) for v in z]
                complete, tail = divmod(mesh * max(instrument.CUTS) - 1, sum(bits))
                stop = (
                    complete * len(bits)
                    + int(np.flatnonzero(np.cumsum(bits) == tail + 1)[0])
                    + 1
                )
                pulse = pulse_speed(mesh, 2 * mesh, rng, True)
                labs.append(
                    {
                        "tag_reference_counts": rng.multinomial(
                            SHOTS, abs(amp) ** 2
                        ).tolist(),
                        "daughter": roles,
                        "spectra": lines,
                        "charge_spin": [spin_charge(v, mesh, rng) for v in z],
                        "light_pulse": pulse,
                        "clock_opportunities_last_bath_cut": stop,
                    }
                )
            setting["meshes"][str(mesh)] = {
                "labs": labs,
                "ideal_return_eigenvalues_re_im": [[v.real, v.imag] for v in z],
            }
        runs[label] = setting
    z = instrument.returns(amp, gate, routed=False)
    direct_times = instrument.bath(z, mesh)
    direct = []
    for rng in rngs:
        direct.append(
            {
                "daughter": instrument.daughter_reader(direct_times, rng),
                "spectra": [spectroscopy(v, mesh, rng) for v in z],
            }
        )
    for station, anchor_lab in enumerate(runs["L12"]["meshes"]["64"]["labs"]):
        anchor_roles = anchor_lab["daughter"]["role_by_outdegree"]
        if anchor_roles is None:
            raise ValueError(
                "The independent daughter reader supplied no middle-role standard"
            )
        reference = anchor_lab["spectra"][anchor_roles[1]]["moving"][0]
        for geometry in runs.values():
            for cut in geometry["meshes"].values():
                lab = cut["labs"][station]
                roles = lab["daughter"]["role_by_outdegree"]
                lab["physical"] = calibration(lab["spectra"], roles, reference)
                if roles is not None:
                    middle = lab["spectra"][roles[1]]["moving"][0]["mass"]
                    lab["within_sample_light_and_upper_to_middle_ratios"] = [
                        lab["spectra"][roles[i]]["moving"][0]["mass"] / middle
                        for i in (0, 2)
                    ]
    return {
        "schema": "oph.mv.reverse_calibration.cyclic_return.v1",
        "census_sha256": hashlib.sha256(raw).hexdigest(),
        "single_anchor": {
            "archive": "L12",
            "mesh": 64,
            "kick_winding": 1,
            "role": "one resolved daughter",
        },
        "persistent_tag_max_total_change": {
            str(n): max(instrument.CUTS) * (2 * instrument.COUPLING) ** 2 / n
            for n in MESHES
        },
        "protocol_sha256": hashlib.sha256(
            (HERE / "PROTOCOL.md").read_bytes()
        ).hexdigest(),
        "seed": SEED,
        "physical_inputs": {
            "middle_role_mass_MeV_c2": MUON_MEV,
            "standard_uncertainty": MUON_STANDARD_UNCERTAINTY,
        },
        "active_versus_idle_phase_check": idle_phase_control(gate, amp, mesh, rngs),
        "clock_words": clocks,
        "stock_bookings": stocks,
        "phase_shots": SHOTS,
        "phase_signed_radius": RADIUS,
        "pair_shots": instrument.PAIR_SHOTS,
        "bath_modes": instrument.SIZE,
        "bath_times": instrument.CUTS,
        "common_bath_amplitude": instrument.COUPLING,
        "chart_circumference": 32,
        "runs": runs,
        "direct_control": direct,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    options = parser.parse_args()

    # Rounding below counting resolution makes floating receipts portable.
    def clean(v):
        if isinstance(v, dict):
            return {k: clean(a) for k, a in v.items()}
        if isinstance(v, (list, tuple)):
            return [clean(a) for a in v]
        if isinstance(v, (float, np.floating)):
            return round(float(v), 11)
        return v

    text = json.dumps(clean(run()), indent=2, allow_nan=False) + "\n"
    path = HERE / "results.json"
    if options.check:
        if text != path.read_text():
            raise SystemExit("Reverse calibration differs")
        print(
            "Reproduced source, charge/spin, daughter graphs, recoil, and single muon calibration."
        )
    else:
        path.write_text(text)


if __name__ == "__main__":
    main()
