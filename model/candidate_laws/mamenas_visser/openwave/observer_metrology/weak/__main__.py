"""Test an independent weak-current and vector-mass relation with finite observer records."""

import argparse
import hashlib
import json
from itertools import product
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_family_measurements.family_discriminators.scalar_boson import (
    __main__ as scalar,
)
from model.experiments.mamenas_visser_family_measurements.gauge_bosons.mass import (
    __main__ as gauge,
)
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.particle_properties.bosons import (
    __main__ as matter,
)
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)

HERE = Path(__file__).resolve().parent
STARTS, LIMIT = 2**30, 2**15
SEEDS = (835087, 835091)
ARMS = (
    "ordinary",
    "endpoint_poles",
    "endpoint_everywhere",
    "radial_high",
    "charged_only_high",
)
PROBES = {
    "Wplus": ("W+", 0, 1),
    "Wminus": ("W-", 1, 0),
    "Znu": ("Z", 0, 0),
    "ZL": ("Z", 1, 1),
    "ZR": ("Z", 2, 2),
    "photonNu": ("photon+", 0, 0),
    "photonL": ("photon+", 1, 1),
    "photonR": ("photon+", 2, 2),
}
PAIR_PROBES = ("Wplus", "Znu", "photonNu", "photonL")
TIMES = np.arange(33)
LAMBDA = 0.70
WEIGHTS = (1 - LAMBDA) / (1 + LAMBDA) * LAMBDA**TIMES
WEIGHTS[1:] *= 2


def radius(n):
    return np.sqrt(2 * np.log(2 * LIMIT / 0.01) / n)


def raw_draw(rng, probabilities):
    p = np.asarray(probabilities, float).round(14)
    if p.min() < -2e-13 or abs(p.sum() - 1) > 1e-11:
        raise ArithmeticError("Incomplete sign or timeout instrument")
    p = np.maximum(p, 0)
    return rng.multinomial(STARTS, p / p.sum()).tolist()


def single(rng, result, agreement):
    h = scalar.HERALD
    counts = raw_draw(
        rng,
        [
            1 - h,
            h * (1 - agreement),
            h * agreement * (1 + result) / 2,
            h * agreement * (1 - result) / 2,
        ],
    )
    n = sum(counts[2:])
    return counts, (counts[2] - counts[3]) / n, radius(n)


def interval(v, r):
    return np.array([v - r, v + r])


def quotient(a, b):
    if b[0] <= 0:
        raise ArithmeticError("Unresolved comparison denominator")
    values = [x / y for x, y in product(a, b)]
    return np.array([min(values), max(values)])


def asset_sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def setup(arm, gw, gy):
    mass, channels = gauge.source_map(
        gw, gy * (np.sqrt(2) if arm.startswith("endpoint_") else 1), False
    )
    if arm == "radial_high":
        mass = mass * 1.25
    if arm == "charged_only_high":
        mass = mass.copy()
        mass[:2] *= 1.25
    currents = matter.matter_vertices(
        gw, gy * (np.sqrt(2) if arm == "endpoint_everywhere" else 1), 0.5
    )
    return mass, channels, currents


def scalar_agreement():
    row = json.loads(sphere.EXCERPT.read_bytes())
    tape = sphere.steps(row)
    sectors = sphere.first_word(row) + [
        contact["peer_sector"] for contact in row["peers"]
    ]
    settings = [np.sqrt(2) if s < 0 else 0 for *_, s in tape]
    word = scalar.operators(tape, sectors, settings)
    return np.array(
        [
            [scalar.observed_tag_probabilities(word, t, s)[s] for t in TIMES]
            for s in (0, 1)
        ]
    )


def field_spectrum(mass, k):
    H = gauge.hamiltonian(k, 64, mass, gauge.LIGHT)
    eig, basis = np.linalg.eigh(H)
    return H, eig, basis


def source_vector(H, v, positive):
    x = np.zeros(len(H), complex)
    x[: len(v)] = v
    if positive:
        image = H @ x
        if np.linalg.norm(image) > 1e-12:
            return (x + image / np.linalg.norm(image)) / np.sqrt(2)
    return x


def return_at_stops(spectrum, v, times, positive=False):
    H, eig, basis = spectrum
    x = source_vector(H, v, positive)
    powers = abs(basis.conj().T @ x) ** 2
    return np.exp(-1j * np.outer(times, eig)) @ powers


def pole(rng, spectrum, v, agree):
    times = (1, 8)
    measured = []
    raw = []
    for t, z in zip(times, return_at_stops(spectrum, v, times, True), strict=True):
        x, mx, rx = single(rng, z.real, agree[t])
        y, my, ry = single(rng, z.imag, agree[t])
        raw.append([x, y])
        obs = complex(mx, my)
        measured.append((-np.angle(obs), np.arcsin(np.hypot(rx, ry) / abs(obs))))
    (one, r1), (eight, r8) = measured
    possible = [
        (eight + 2 * np.pi * n) / 8
        for n in range(-4, 5)
        if abs((eight + 2 * np.pi * n) / 8 - one) <= r1 + r8 / 8
    ]
    if len(possible) != 1:
        raise ValueError("Independent short clock leaves an ambiguous eight-word pole")
    return raw, interval(possible[0], r8 / 8)


def timed_pair(rng, trace, vertex, agreement):
    # One matter emission and its inverse absorption bracket the same material field.
    # A waiting-time coin selects one finite circuit. Both histories including
    # a timeout are counted before conditioning on the scalar preparation.
    signed = abs(vertex) ** 2 * trace.real
    probs = (
        (WEIGHTS * agreement)[:, None] * (1 + np.column_stack((signed, -signed))) / 2
    )
    timeout = 1 - sum(WEIGHTS)
    h = scalar.HERALD
    raw = raw_draw(
        rng,
        [1 - h, h * np.dot(WEIGHTS, 1 - agreement), h * timeout, *(h * probs.ravel())],
    )
    n = sum(raw[2:])
    xy = np.array(raw[3:]).reshape(-1, 2)
    estimate = (xy[:, 0].sum() - xy[:, 1].sum()) / n
    return raw, interval(estimate, radius(n))


def predicted_transfer(pole_box, vertex_box, k):
    # At zero momentum a photon probe uses its independently measured standing bound.
    lattice_p = 2 * 64 / gauge.LENGTH * np.sin(np.pi * k / 64)
    poles_sq = np.sort(pole_box**2)
    if pole_box[0] <= 0 <= pole_box[1]:
        poles_sq[0] = 0
    energy = np.sqrt(
        np.array([min(poles_sq), max(poles_sq)])
        + lattice_p**2 * np.array([0.249, 0.251])
    )
    mid = energy.mean()
    average = WEIGHTS @ np.cos(TIMES * mid)
    error = (WEIGHTS @ TIMES) * np.ptp(energy) / 2
    amplitudes = np.sort(np.sin(vertex_box) ** 2)
    if vertex_box[0] <= 0 <= vertex_box[1]:
        amplitudes[0] = 0
    values = [
        a * b
        for a, b in product(
            (min(amplitudes), max(amplitudes)), interval(average, error)
        )
    ]
    return np.array([min(values), max(values)])


def measure(rng, arm, gw, gy, tags):
    mass, channels, currents = setup(arm, gw, gy)
    agree = tags[int(arm.endswith("high"))]
    spectra = {k: field_spectrum(mass, k) for k in (0, 2)}
    raw = {"pole": {}, "current": {}, "two_vertex": {}}
    poles = {}
    vertices = {}
    amplitudes = {}
    absorbers = {
        field: matter.absorption(channels[field][0], currents)
        for field in ("W+", "W-", "Z", "photon+")
    }
    for which in ("W+", "Z", "photon+"):
        hist, poles[which] = pole(rng, spectra[0], channels[which][0], agree)
        raw["pole"][which] = hist
    for key, (which, out, source) in PROBES.items():
        amp = absorbers[which][out, source]
        if abs(amp.imag) > 1e-12:
            raise ArithmeticError("Chosen signed vertex has an imaginary calibration")
        amplitudes[key] = amp.real
        hist, m, r = single(rng, amp.real, agree[1])
        raw["current"][key] = hist
        vertices[key] = np.arcsin(interval(m, r))
    ratio_m = quotient(poles["W+"], poles["Z"])
    ratio_j = quotient(vertices["Wplus"], np.sqrt(2) * vertices["Znu"])
    jl, jr = vertices["ZL"], vertices["ZR"]
    angle = quotient(jr, 2 * (jr - jl[::-1]))
    transfer = {}
    for key, k in product(PAIR_PROBES, (0, 2)):
        which = PROBES[key][0]
        v = channels[which][0]
        z = return_at_stops(spectra[k], v, TIMES)
        if max(abs(z.imag)) > 1e-12:
            raise ArithmeticError("Nonreal material transfer")
        hist, actual = timed_pair(rng, z, amplitudes[key], agree)
        pred = predicted_transfer(poles[which], vertices[key], k)
        transfer[f"{key}_{k}"] = {
            "predicted": pred,
            "measured": actual,
            "agrees": max(pred[0], actual[0]) <= min(pred[1], actual[1]),
        }
        raw["two_vertex"][f"{key}_{k}"] = hist
    return raw, {
        "pole": poles,
        "vertices": vertices,
        "pole_ratio": ratio_m,
        "current_ratio": ratio_j,
        "rho": quotient(ratio_m**2, ratio_j**2),
        "leptonic_sine_squared": angle,
        "two_vertex": transfer,
    }


def normalize(x):
    if isinstance(x, dict):
        return {k: normalize(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, np.ndarray)):
        return [normalize(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return round(float(x), 11)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def run():
    scan = next(
        r
        for r in json.loads(gauge.SEAM.read_bytes())["results"]
        if r["source_squared_mismatch"] == 0.64
    )
    (gw, gy), boxes = gauge.measured_coefficients(scan, True)
    tags = np.clip(scalar_agreement(), 0, 1)
    if np.min(tags) < 1 - 1e-12:
        raise ArithmeticError(
            "Scalar frame fails to recognize its tag through the held times"
        )
    recorded = []
    raw = []
    clocks = json.loads((rest.HERE / "results.json").read_bytes())["clock_bits"]
    for seed, bits in zip(SEEDS, clocks, strict=True):
        rng = np.random.default_rng(seed)
        grouped = {}
        hists = {}
        for arm in ARMS:
            hists[arm], grouped[arm] = measure(rng, arm, gw, gy, tags)
        grouped["opportunity_of_32nd_accepted_tick"] = [
            i for i, b in enumerate(bits, 1) if b
        ][31]
        recorded.append(grouped)
        raw.append(hists)
    # Original independent uncertainty in the rate hierarchy is kept separate.
    ranges = {}
    for factor in (1.0, np.sqrt(2)):
        ratios = [
            (factor * y / x) ** 2 / (1 + (factor * y / x) ** 2)
            for x, y in product(*boxes)
        ]
        ranges["one" if factor == 1 else "two"] = [min(ratios), max(ratios)]
    return normalize(
        {
            "schema": "oph.mv.weak-current-poles.v1",
            "starts": STARTS,
            "seeds": SEEDS,
            "bounds_budget": LIMIT,
            "material_rates": [gw, gy],
            "prior_rate_intervals": boxes,
            "angle_ranges_from_prior_rates": ranges,
            "source_sha256": asset_sha(gauge.SEAM),
            "cell_sha256": asset_sha(sphere.EXCERPT),
            "protocol_sha256": asset_sha(HERE / "PROTOCOL.frozen.txt"),
            "clock_sha256": asset_sha(rest.HERE / "results.json"),
            "delay_weights": WEIGHTS,
            "timeout_probability": 1 - sum(WEIGHTS),
            "labs": recorded,
            "counts": raw,
        }
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    data = run()
    dest = HERE / "results.json"
    if args.check:
        if data != json.loads(dest.read_bytes()):
            raise SystemExit("Weak-current and pole records differ")
        print("Both weak-current, pole and held two-vertex banks reproduced.")
    else:
        dest.write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
