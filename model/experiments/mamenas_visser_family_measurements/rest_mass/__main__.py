"""Measure a resting excitation against its material host and independently by recoil."""

import argparse
import hashlib
import json
from functools import cache
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation
from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.interval_echo.clock import material_replay
from model.executable_model import federation
from model.experiments.interval_echo_clock.publication import SCHEDULE
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.repair_inertia import (
    __main__ as guide,
)

HERE = Path(__file__).resolve().parent
SEED = 982473
SHOTS = 2**29
STOCK_SHOTS = 2**33
MESHES = (1, 16, 32, 64)
WINDINGS = (2, 3)
LENGTH = 32
DURATION = 2
ANCHOR_MEV = 0.51099895069
# One simultaneous event covers signed detector means, both stations, all settings.
MEAN_RADIUS = np.sqrt(2 * np.log(2 * 2048 / 0.01) / SHOTS)


def unit_phase_read(amplitude, rng):
    counts = [
        int(rng.binomial(SHOTS, (1 + np.clip(v, -1.0, 1.0)) / 2))
        for v in (amplitude.real, amplitude.imag)
    ]
    x, y = 2 * np.array(counts) / SHOTS - 1
    phase = float(np.arctan2(y, x))
    radius = float(np.arcsin(np.sqrt(2) * MEAN_RADIUS / np.hypot(x, y)))
    return {
        "positive_X_Y": counts,
        "phase": phase,
        "phase_interval": [phase - radius, phase + radius],
    }


def source_ports(excerpt):
    # Fix the first three matching addresses by the returned sector word alone.
    return [i for i, b in enumerate(sphere.first_word(excerpt)) if b == 1][:3]


def comparison_stock(mesh, rng):
    if mesh == 1:
        return {
            "source": "archived aa=bb=+1, ab=-1 on fired services",
            "contrast": np.sqrt(2.0),
        }
    # Pure comparison stocks at a common target; all hosts share this one live booking.
    s = np.sqrt(2.0) / mesh
    a = np.eye(6)[0]
    b = np.sqrt(1 - s * s / 2) * a + s / np.sqrt(2) * np.eye(6)[1]
    ab_minus = int(rng.binomial(STOCK_SHOTS, (1 - abs(np.vdot(a, b)) ** 2) / 2))
    return {
        "source": "fresh common stock",
        "shots": STOCK_SHOTS,
        "minus_aa_bb_ab": [0, 0, ab_minus],
        "contrast": np.sqrt(4 * ab_minus / STOCK_SHOTS),
    }


@cache
def turn(edge, contrast, sector):
    a, b = edge
    generators = law.generators(*law.port_vectors())
    family = law.kraus(
        law.seam_unitary(law.seam_terms(generators[a], generators[b]), contrast)
    )
    block = slice(3 * sector, 3 * sector + 3)
    return family[sector][block, block]


def material(tape, port, sector, contrast):
    service = np.eye(3)
    fired = []
    for tick, (a, b, labels, sign) in enumerate(tape):
        if port in (a, b) and sign < 0:
            fired.append([tick, list(labels)])
            service = turn(labels, contrast, sector) @ service
    return service, fired


def ideal_limit(tape, port, sector):
    vectors = law.port_vectors()[sector]
    total = np.zeros(3)
    for a, b, (i, j), sign in tape:
        if port in (a, b) and sign < 0:
            total += (vectors[i] + vectors[j]) / 4
    return float(law.THETA * np.sqrt(2.0) * np.linalg.norm(total))


def modes(service):
    vector = Rotation.from_matrix(service.real).as_rotvec()
    norm = np.linalg.norm(vector)
    axis = vector / norm if norm > 1e-12 else np.array([0.0, 0.0, 1.0])
    _, basis = np.linalg.eigh(1j * law.hat(axis))
    # Measured return amplitude is e^{-ig} on the positive-energy circular branch.
    circular = basis[:, [2, 0]]
    coin = circular.conj().T @ service @ circular
    return basis[:, 1], circular, coin


def returning_wave(coin, q, routed):
    shift = (
        np.cos(2 * q) * np.eye(2) - 1j * np.sin(2 * q) * guide.X
        if routed
        else np.eye(2)
    )
    return coin @ shift @ coin


def eigen_return(coin, q, ticks, routed):
    pair = returning_wave(coin, q, routed)
    values, frame = np.linalg.eig(pair)
    # Fixed principal, positive-energy band of the two-tick walk.
    k = int(np.argmin(np.angle(values)))
    enrolled = frame[:, k]
    return np.vdot(enrolled, np.linalg.matrix_power(pair, ticks // 2) @ enrolled)


def finite_gap(q, difference_per_tick):
    # Unique decreasing recoil branch on [0, pi/2], q in (0, pi/2).
    d = np.clip(difference_per_tick, -q, q)
    n = max(0.0, np.cos(2 * d) - np.cos(2 * q))
    return float(np.arctan2(n, np.sin(2 * d)) / 2)


def continuum_mass(p, recoil_energy, speed):
    if recoil_energy <= 0 or speed <= 0:
        return None
    return (p * p - (recoil_energy / speed) ** 2) / (2 * recoil_energy)


def wavelength(size, winding, rng):
    q = 2 * np.pi * winding / size
    record = unit_phase_read(np.exp(1j * q), rng)
    interval = size * np.array(record["phase_interval"]) / (2 * np.pi)
    lo, hi = int(np.ceil(interval[0])), int(np.floor(interval[1]))
    if lo != hi or lo <= 0:
        raise ArithmeticError("Ruler did not resolve one positive winding")
    return {**record, "winding": lo, "winding_interval": interval.tolist()}


def pulse_speed(mesh, ticks, rng, routed):
    size = LENGTH * mesh
    wave = np.zeros((size, 2), dtype=complex)
    wave[0] = np.array([1.0, 1.0]) / np.sqrt(2)
    wave = guide.trace_flight(wave, np.eye(2), ticks, routed)
    probabilities = np.sum(abs(wave) ** 2, axis=1)
    hits = rng.multinomial(SHOTS, probabilities / probabilities.sum())
    sites = np.flatnonzero(hits)
    if len(sites) != 1:
        raise ArithmeticError("The calibration pulse did not resolve one position")
    arrival = int(sites[0])
    return {
        "launch_site": 0,
        "arrival_site": arrival,
        "arrivals": int(hits[arrival]),
        "accepted_ticks": ticks,
        "speed": (arrival / mesh) / (ticks / mesh),
    }


def recoil_read(coin, mesh, winding, ticks, speed, rng, routed):
    ruler = wavelength(LENGTH * mesh, winding, rng)
    p = 2 * np.pi * ruler["winding"] / LENGTH
    q = p / mesh
    at_rest = eigen_return(coin, 0, ticks, routed)
    in_flight = eigen_return(coin, q, ticks, routed)
    # A recombined pair of momentum paths in the same excitation. Any common phase drops out.
    meter = unit_phase_read(np.conj(in_flight) * at_rest, rng)
    duration = ticks / mesh
    de = meter["phase"] / duration
    elo, ehi = np.asarray(meter["phase_interval"]) / duration
    point = ci = rel = rel_ci = None
    if speed:
        point = mesh * finite_gap(q, de / mesh) / speed**2
        ci = [mesh * finite_gap(q, v / mesh) / speed**2 for v in (ehi, elo)]
        rel = continuum_mass(p, de, speed)
        if elo > 0:
            rel_ci = [continuum_mass(p, v, speed) for v in (ehi, elo)]
    return {
        "wavelength": ruler,
        "recoil": meter,
        "energy_transfer": de,
        "energy_interval": [elo, ehi],
        "finite_rest_mass": point,
        "finite_interval": ci,
        "relativistic_mass": rel,
        "relativistic_interval": rel_ci,
    }


def stationary(service, axis, circular, ticks, mesh, rng):
    evolved = np.linalg.matrix_power(service, ticks)
    host = np.vdot(axis, evolved @ axis)
    excited = np.vdot(circular[:, 0], evolved @ circular[:, 0])
    # Both paths have the same returned sharp sector and conserved material load.
    record = unit_phase_read(np.conj(excited) * host, rng)
    return {
        **record,
        "energy": record["phase"] * mesh / ticks,
        "energy_interval": (
            np.asarray(record["phase_interval"]) * mesh / ticks
        ).tolist(),
    }


def source_bank(sample, axis, circular, rng):
    effects = np.column_stack([axis, circular])
    probabilities = abs(effects.conj().T @ sample) ** 2
    hits = rng.multinomial(SHOTS, probabilities / probabilities.sum())
    # Each of the independent phase banks needs SHOTS newly heralded members.
    # Count the refused preparations up to that number of successes.
    refusals = int(rng.negative_binomial(SHOTS, probabilities[1]))
    return {
        "counts_axial_circular_plus_minus": hits.tolist(),
        "enrolled_fraction": hits[1] / SHOTS,
        "repeated_enrollment_successes": SHOTS,
        "repeated_enrollment_refusals": refusals,
    }


def calibrate(target, anchor):
    x, xl = target["finite_rest_mass"], target["finite_interval"]
    y, yl = anchor["finite_rest_mass"], anchor["finite_interval"]
    return {
        "mass_MeV_c2": ANCHOR_MEV * x / y,
        "interval_MeV_c2": [ANCHOR_MEV * xl[0] / yl[1], ANCHOR_MEV * xl[1] / yl[0]],
    }


def run():
    excerpt = json.loads(sphere.EXCERPT.read_bytes())
    tape = sphere.steps(excerpt)
    targets = source_ports(excerpt)
    sector = sphere.first_word(excerpt)
    workload = [
        sum(sign < 0 and p in (a, b) for a, b, _, sign in tape) for p in range(12)
    ]
    matched = [
        i
        for i, n in enumerate(workload)
        if n == workload[targets[-1]]
        and sector[i] == sector[targets[-1]]
        and i not in targets
    ]
    ports = targets + matched
    blank = workload.index(0)
    rng = np.random.default_rng(SEED)
    bookings = {str(n): comparison_stock(n, rng) for n in MESHES}
    samples = {
        p: material(tape, p, sector[p], np.sqrt(2.0))[0] @ np.eye(3)[0] for p in ports
    }
    clock_tapes = []
    for seed in (31, 2026112301):
        log = material_replay(federation(0), 18 * SCHEDULE, seed=seed)
        bits = [int(e["tick"]) for e in log["local_events"]]
        if sum(bits) != log["reunion"]["traveller"] or sum(bits) < DURATION * max(
            MESHES
        ):
            raise ValueError("Two clock readers failed to confirm the full exposure")
        clock_tapes.append(bits)
    banks = [
        np.random.default_rng(s) for s in np.random.SeedSequence(SEED + 1).spawn(2)
    ]
    runs = []
    for mesh in MESHES:
        ticks = DURATION * mesh
        contrast = bookings[str(mesh)]["contrast"]
        labs = []
        for bits, bank in zip(clock_tapes, banks, strict=True):
            stop = int(np.flatnonzero(np.cumsum(bits) == ticks)[0]) + 1
            speed = pulse_speed(mesh, ticks, bank, True)
            records = {}
            for p in ports:
                service, fired = material(tape, p, sector[p], contrast)
                axis, circular, coin = modes(service)
                # Apply the actual selective projector to the archived stock. The path
                # splitter and the stationary host reader use this delivered vector.
                positive = circular[:, 0]
                selected = positive * np.vdot(positive, samples[p])
                if np.linalg.norm(selected) <= 1e-12:
                    raise ArithmeticError(
                        "The archived stock never enrolls this excitation"
                    )
                delivered = circular.copy()
                delivered[:, 0] = selected / np.linalg.norm(selected)
                # The coherent embedding into each momentum path uses a fixed lab
                # frame. The phase of a heralded vector cancels upon recombination.
                row = {
                    "active_edges": fired,
                    "selection": source_bank(samples[p], axis, circular, bank),
                    "stationary": stationary(
                        service, axis, delivered, ticks, mesh, bank
                    ),
                    "one_cycle": stationary(service, axis, delivered, 1, mesh, bank),
                }
                row["moving"] = [
                    recoil_read(coin, mesh, n, ticks, speed["speed"], bank, True)
                    for n in WINDINGS
                ]
                records[str(p)] = row
            blank_coin = modes(material(tape, blank, sector[blank], contrast)[0])[2]
            empty = recoil_read(
                blank_coin, mesh, WINDINGS[0], ticks, speed["speed"], bank, True
            )
            parked_speed = pulse_speed(mesh, ticks, bank, False)
            parked_coin = modes(
                material(tape, ports[0], sector[ports[0]], contrast)[0]
            )[2]
            parked = recoil_read(
                parked_coin,
                mesh,
                WINDINGS[0],
                ticks,
                parked_speed["speed"],
                bank,
                False,
            )
            labs.append(
                {
                    "clock_opportunities": stop,
                    "accepted_ticks": ticks,
                    "pulse": speed,
                    "ports": records,
                    "zero_turn_routed": empty,
                    "onsite_only": {"pulse": parked_speed, "recoil": parked},
                }
            )
        runs.append({"mesh": mesh, "labs": labs})
    # Fix the physical unit once per independent station. All other wavelengths,
    # sources, and coarser runs use this same recorded denominator.
    anchors = [lab["ports"][str(ports[0])]["moving"][0] for lab in runs[-1]["labs"]]
    for run_record in runs:
        for lab, anchor in zip(run_record["labs"], anchors, strict=True):
            for row in lab["ports"].values():
                row["calibrated"] = [
                    {"mass_MeV_c2": ANCHOR_MEV, "interval_MeV_c2": [ANCHOR_MEV] * 2}
                    if kick is anchor
                    else calibrate(kick, anchor)
                    for kick in row["moving"]
                ]
    return {
        "schema": "oph.mv.rest-mass.v1",
        "level": excerpt["level"],
        "cell": excerpt["cell"],
        "source_sha256": hashlib.sha256(sphere.EXCERPT.read_bytes()).hexdigest(),
        "ideal_limit_chart_masses": {
            str(p): ideal_limit(tape, p, sector[p]) for p in [*ports, blank]
        },
        "ports": ports,
        "targets": targets,
        "matched_ports": matched,
        "zero_turn_port": blank,
        "windings": WINDINGS,
        "clock_bits": clock_tapes,
        "bookings": bookings,
        "shots": SHOTS,
        "alpha": 0.01,
        "signed_mean_radius": MEAN_RADIUS,
        "circumference": LENGTH,
        "calibration_MeV_c2": ANCHOR_MEV,
        "anchor": {"mesh": max(MESHES), "port": ports[0], "winding": WINDINGS[0]},
        "runs": runs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "results.json"
    if args.check:
        from numpy.testing import assert_allclose

        def compare(a, b):
            if isinstance(a, dict):
                assert a.keys() == b.keys()
                for k in a:
                    compare(a[k], b[k])
            elif isinstance(a, (list, tuple)):
                assert len(a) == len(b)
                for x, y in zip(a, b, strict=True):
                    compare(x, y)
            elif isinstance(a, (float, np.floating)):
                assert_allclose(a, b, rtol=2e-10, atol=2e-11)
            else:
                assert a == b

        compare(result, json.loads(path.read_bytes()))
        print("Replayed the clock, enrollments, recoil banks and physical calibration.")
    else:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
