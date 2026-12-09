"""Isolate the central electric energy and calibrate its gain with clocked exchanges."""

import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp
from mpmath.ctx_iv import MPIntervalContext

from .....electric import ElectricField, swap_term
from ....row_27.tagged_clock_survey import measure as six
from . import matched_rim as mr

HERE = Path(__file__).resolve().parent
IV = MPIntervalContext()
IV.dps = 40
SHOTS = 2**22


def stationary_readers(h, groups, observables):
    """Project each observable into the simple-spectrum commutant and apply the preparation."""
    m = 18 * h
    n = h.rows
    assert sp.gcd(m.charpoly().as_poly(), m.charpoly().as_poly().diff()).degree() == 0
    bases, traces = [], []
    power = sp.eye(n)
    for i in range(2 * n - 1):
        traces.append(power.trace())
        if i < n:
            bases.append(power)
        if i < 2 * n - 2:
            power = power * m
    gram = sp.Matrix(n, n, lambda i, j: traces[i + j])
    diagonals = sp.Matrix.vstack(*(b.diagonal() for b in bases))
    functions = sp.Matrix(
        [
            [sum(b[i, j] * o[j, i] for i, j in o.todok()) for b in bases]
            for o in observables
        ]
    )
    return functions * gram.inv(method="DM") * diagonals * groups


def instrument(words, nodes, edges, fixture):
    faces = fixture["faces"]
    frame = [(nodes[a], nodes[b]) for a, b in edges]
    decoder = {}
    readings = []
    marks = []
    for _, flux in words:
        field = {(a, b): e for a, b, e in fixture["electric"]}
        for (a, b), value in zip(frame, flux, strict=True):
            field[tuple(sorted((a, b)))] = value if a < b else -value
        f = ElectricField(field, field, faces=faces)
        trace = [f.read(203, 200)]
        for _ in range(2):
            f.step()
            trace.append(f.read(203, 200))
        assert trace[0] == trace[1] == 0
        assert decoder.setdefault(trace[2], flux[0] ** 2) == flux[0] ** 2
        readings.append(trace[2])
        marks.append(trace)
    spacing = min(b - a for a, b in zip(sorted(decoder), sorted(decoder)[1:]))
    assert len(decoder) == 14 and spacing == Fraction(1, 81)
    return decoder, readings


def flux_loop(fixture, rows):
    # One direct transposition, then the same endpoint transposition on the other five sides.
    (face,) = [f for f in fixture["faces"] if 52 in f and 40 in f and 248 in f]
    assert face == [52, 40, 228, 248, 200, 20]
    labels = {
        n: {1: 1, 0: 4, -3: 5}[rows[str(n)]["charge"]] if rows[str(n)]["load"] else 0
        for n in face
    }
    original = dict(labels)
    flux = {(a, b): v for a, b, v in fixture["electric"]}
    saved = dict(flux)
    route = [52, 20, 200, 248, 228, 40]
    path = list(zip(route, route[1:]))
    for a, b in [(52, 40), *path, *reversed(path[:-1])]:
        key = tuple(sorted((a, b)))
        sign = 1 if a < b else -1
        term = swap_term(labels[a], labels[b], sign * flux[key])
        labels[a], labels[b], flux[key] = term.left, term.right, sign * term.flux
    assert labels == original
    central = (40, 52)
    assert (-saved[central], -flux[central]) == (3, 0)
    for a, b in zip(face, face[1:] + face[:1]):
        assert (1 if a < b else -1) * (
            flux[tuple(sorted((a, b)))] - saved[tuple(sorted((a, b)))]
        ) == -3
    return [int(-saved[central]), int(-flux[central])]


def enclose(x):
    return [math.nextafter(float(x.a), -math.inf), math.nextafter(float(x.b), math.inf)]


def spectroscopy(fluxes, strength, exchange, bias, rng):
    # A detector sees only binary stock outcomes and its locally booked exposures.
    n = 2**22
    epsilon = math.sqrt(
        math.log(1200) / (2 * n)
    )  # simultaneous 99% over these six banks
    detunings, counts = [], []
    for f in fluxes:
        h = np.array(
            [
                [strength * f**2, -exchange / 2],
                [-exchange / 2, strength * (f - 3) ** 2 + bias],
            ]
        )
        eigen, rotation = np.linalg.eigh(h)

        def evolve(vector, t):
            return rotation @ (np.exp(-1j * t * eigen) * (rotation.T @ vector))

        outcomes = [abs(evolve([1, 0], t)[1]) ** 2 for t in (1, 2)]
        outcomes.append(abs(evolve(np.ones(2) / np.sqrt(2), 1)[0]) ** 2)
        bank = [int(rng.binomial(n, p)) for p in outcomes]
        counts.append(bank)
        p, q, r = [IV.mpf(v) / n + IV.mpf([-epsilon, epsilon]) for v in bank]
        c = q / (4 * p)
        assert 0 < c.a and c.b < 1
        gap = 2 * IV.atan2(IV.sqrt(1 - c), IV.sqrt(c))
        j = gap * IV.sqrt(p / (1 - c))
        detunings.append(j * (r - IV.mpf(1) / 2) / p)
    slope = (detunings[1] - detunings[0]) / 18
    bounds = enclose(slope)
    assert bounds[0] < strength < bounds[1]
    return dict(stocks_per_bank=n, counts=counts, gain_interval_99=bounds)


def run(archive=None):
    fixture = json.loads((six.HERE / "source.json").read_bytes())
    source = json.loads((HERE / "source.json").read_bytes())
    assert fixture["manifest_sha256"] == source["manifest_sha256"] == mr.EXPECTED_SOURCE
    run_directory = (
        archive / fixture["release"] / "observations" / fixture["run"]
        if archive
        else None
    )
    nodes, edges, cut = mr.release.archive(run_directory)
    if archive:
        assert six.archive_fixture(archive) == fixture
    words, terms, swaps, _ = mr.release.chamber(edges)
    h = sum(terms, sp.zeros(len(words)))
    groups = defaultdict(list)
    for i, (v, _) in enumerate(words):
        groups[(v[:2], tuple(sorted(v[2:4])), tuple(sorted(v[4:])))].append(i)
    classes = list(groups.values())
    selectors = sp.Matrix(
        len(words),
        len(classes),
        lambda i, j: sp.Rational(int(i in classes[j]), len(classes[j])),
    )
    n = len(words)

    def diag(values):
        return sp.diag(*values)

    leaf = [diag([int(w[0][k] == s) for w in words]) for k in (2, 4) for s in (4, 5)]
    parity = [(sp.eye(n) - s) / 2 for s in swaps]
    parity_sharp = [diag(p.diagonal()) for p in parity]
    flux = [diag([w[1][i] for w in words]) for i in range(5)]
    squares = [f**2 for f in flux]
    observables = [sp.eye(n), *leaf, *parity, *parity_sharp, *flux, *squares]
    rows = stationary_readers(h, selectors, observables)
    constraints = rows[
        :20, :
    ]  # trace, leaf, odd and sharp-odd means, all five flux means
    rows_independent = [0, 1, 2, 3, 4, 5, 6, 8, 10, 11, 13, 15]
    reduced = constraints[rows_independent, :]
    counts = {str(p): mr.minor_counts(reduced, p) for p in (1000003, 1000033)}
    assert set(counts.values()) == {math.comb(14, 12)}
    signed, delta_f2 = mr.contrast(reduced, tuple(range(1, 14)), rows[20, :])
    assert constraints * signed == sp.zeros(20, 1)
    assert rows[21:, :] * signed == sp.zeros(4, 1)
    stationary_energy = delta_f2 / 18
    assert (h.diagonal() * selectors * signed)[0] == stationary_energy

    diag_means, _, residual = mr.stationary_diagonals(h, selectors)
    sharp_delta = diag_means * signed
    assert (h.diagonal() * sharp_delta)[0] == stationary_energy
    decoder, signals = instrument(words, nodes, edges, fixture)
    assert sum(sp.Rational(s) * dp for s, dp in zip(signals, sharp_delta)) == 0
    decoded = sp.Matrix([[decoder[s] for s in signals]])
    assert (decoded * sharp_delta)[0] == delta_f2
    # Independently evolve and count all ten local energy contributions in each arm.
    eigen, basis = np.linalg.eigh(np.asarray(h, dtype=float))
    rng = np.random.default_rng(20261209263)
    allowed = sorted(set(signals))
    prep_error = np.sqrt(n) * residual + 12 / 2**32
    bound = (max(decoder.values()) / 18) * (
        math.sqrt(math.log(200) / SHOTS) + 2 * prep_error
    )

    def acquire_remote(vector, predicted, generator):
        densities, banks, estimates = [], [], []
        for sign in (1, -1):
            weights = vector.applyfunc(lambda x: max(0, sign * x))
            prob = np.array(selectors * weights, dtype=float).ravel()
            rho = (basis @ np.diag((basis**2).T @ prob)) @ basis.T
            exact = np.array(diag_means * weights, dtype=float).ravel()
            assert np.max(abs(exact - rho.diagonal())) < 1e-11
            densities.append(rho)
            probabilities = [
                sum(p for x, p in zip(signals, exact) if x == value)
                for value in allowed
            ]
            bank = generator.multinomial(SHOTS, probabilities).tolist()
            banks.append(bank)
            estimates.append(
                sum(c * decoder[s] for c, s in zip(bank, allowed)) / (18 * SHOTS)
            )
        value = estimates[0] - estimates[1]
        assert value - bound > 0 and abs(value - float(predicted)) < bound
        return densities, banks, value

    densities, remote_counts, estimate = acquire_remote(signed, stationary_energy, rng)
    # This independent contrast omits class 12. Both contrasts have the same
    # energy and strain cancellation mechanism, without proportional selectors.
    held, held_square = mr.contrast(
        reduced, tuple(i for i in range(14) if i != 12), rows[20, :]
    )
    assert held[0] != 0 and signed[0] == 0 and signed[12] != 0 and held[12] == 0
    assert constraints * held == sp.zeros(20, 1) and rows[21:, :] * held == sp.zeros(
        4, 1
    )
    held_energy = held_square / 18
    assert (
        (h.diagonal() * selectors * held)[0]
        == (h.diagonal() * diag_means * held)[0]
        == held_energy
    )
    assert (decoded * diag_means * held)[0] == held_square
    _, held_banks, held_estimate = acquire_remote(
        held, held_energy, np.random.default_rng(20261209266)
    )
    energy_ratio = held_square / delta_f2
    assert (rows * (held - energy_ratio * signed)) == sp.zeros(rows.rows, 1)
    source_counts = {}
    for label, ds, seed in [
        ("stationary", densities, 20261209264),
        ("after_sharp", [np.diag(d.diagonal()) for d in densities], 20261209265),
    ]:
        source_counts[label] = mr.booked_counts(
            words, terms, swaps, ds, stationary_energy, prep_error, seed
        )
    loop = flux_loop(fixture, source["rows"])
    calibration = {
        key: spectroscopy(loop, b, j, bias, rng)
        for key, b, j, bias in [
            ("registered", 1 / 18, 1, 0),
            ("double_capacitor_gain", 1 / 9, 0.8, 0.125),
            ("half_capacitor_gain", 1 / 36, 1.1, -0.125),
        ]
    }
    assert (
        calibration["half_capacitor_gain"]["gain_interval_99"][1]
        < calibration["registered"]["gain_interval_99"][0]
    )
    assert (
        calibration["registered"]["gain_interval_99"][1]
        < calibration["double_capacitor_gain"]["gain_interval_99"][0]
    )
    return dict(
        release=fixture["release"],
        manifest_sha256=source["manifest_sha256"],
        portable_source_sha256=sha256((HERE / "source.json").read_bytes()).hexdigest(),
        flux_orientation=[52, 40],
        owners=nodes,
        independent_rows=rows_independent,
        nonzero_twelve_column_minors=counts,
        selector_weights={str(i): str(q) for i, q in enumerate(signed) if q},
        central_squared_flux_difference=round(float(delta_f2), 12),
        energy_difference_before_and_after_sharp=round(float(stationary_energy), 12),
        energy_counts=source_counts,
        receiver=203,
        receiver_mark=5,
        receiver_flux_and_central_flux_squared=[[str(s), decoder[s]] for s in allowed],
        samples_per_arm=SHOTS,
        remote_counts=remote_counts,
        remote_energy_estimate=round(estimate, 9),
        remote_energy_interval_99=[
            round(estimate - bound - 1e-9, 9),
            round(estimate + bound + 1e-9, 9),
        ],
        independent_comparison=dict(
            selector_weights={str(i): str(q) for i, q in enumerate(held) if q},
            energy_before_and_after_sharp=round(float(held_energy), 12),
            central_squared_flux_difference=round(float(held_square), 12),
            active_mass_proportionality_if_common_strain_class=round(
                float(energy_ratio), 12
            ),
            remote_counts=held_banks,
            remote_energy_estimate=round(held_estimate, 9),
            remote_energy_interval_99=[
                round(held_estimate - bound - 1e-9, 9),
                round(held_estimate + bound + 1e-9, 9),
            ],
        ),
        central_calibration_fluxes=loop,
        central_coefficient_calibration=calibration,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--archive", type=Path, help="root containing the release and its observations"
    )
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = run(args.archive)
    if args.verify:
        assert result == json.loads((HERE / "central-variance.json").read_bytes())
        print(
            "Verified isolated central variance, preserved energy contrast, exterior counts and independent gain calibration."
        )
    else:
        print(json.dumps(result, indent=2))
