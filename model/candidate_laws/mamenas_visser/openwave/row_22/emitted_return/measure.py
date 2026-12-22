"""Compare returns on the archived mark admitted by the emitted-line circuit."""

import argparse
import gzip
import json
from itertools import product
from math import log, sqrt
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest
from ...row_24.current_coincidence import (
    coherent_arrival,
    emission_eraser,
    held_release,
)
from ..archive_phase.measure import probabilities
from ..closed_route import measure as closed
from ..encoded_cycle import measure as encoded
from ..shared_route_record import measure as shared
from ..source_orientation.measure import PLANES, receiver

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json.gz"
SHOTS = 2**34
CALIBRATION_SHOTS = 2**25
SEEDS = (302401, 302411)
FAMILY = 2**18
TOL = 2e-12
COUNT_ROUNDING = 1e-7
PORTS = (0, 1, 5)
ROUTE = (*PORTS, PORTS[0])
WORDS = coherent_arrival.WORDS
ARMS = ("upper", "conjugate", "axial", "address_copy")
CYCLE = np.roll(np.eye(3), 1, axis=0)


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=TOL)


def preparation(mark, neutral, sources, turns, arm):
    tag, ray, source, admission = sources["host" if arm == "axial" else "emitted"]
    if arm == "conjugate":
        ray = ray.conj()
    stocks = (mark, ray, neutral[:, 1])
    blocks = emission_eraser.arrival_blocks(stocks, turns)
    blocks = blocks["read_route" if arm == "address_copy" else "no_pointer"]
    masses = (abs(blocks) ** 2).sum(axis=(1, 3, 4))
    selected = blocks[emission_eraser.WORD, :, emission_eraser.TARGET]
    accepted = np.einsum("pij,pkj->ik", selected, selected.conj())
    # Recompute the enrolled arrival from individual swap histories.
    histories = coherent_arrival.paths(
        stocks,
        WORDS[emission_eraser.WORD],
        turns,
        "flag_before_final" if arm == "address_copy" else "coherent",
    )
    independent = np.zeros((3, 3), complex)
    for wave in histories:
        port = emission_eraser.TARGET
        marked = np.moveaxis(coherent_arrival.locate(wave, port), port, 0).reshape(3, 9)
        independent += marked @ marked.conj().T
    close(accepted, independent)
    reach = masses[emission_eraser.WORD, emission_eraser.TARGET]
    close(accepted.trace(), reach)
    masses[emission_eraser.WORD, emission_eraser.TARGET] = 0
    return accepted / reach, masses, reach, source, tag, admission


def pulse(word):
    forward = shared.routed(PORTS, ROUTE, word)
    reverse = shared.routed(PORTS, ROUTE[::-1], word)
    relative = [b.conj().T @ a for a, b in zip(forward[1], reverse[1], strict=True)]
    inverse_edges = [
        closed.booked_edge(a, b, "inverse") for a, b in zip(ROUTE, ROUTE[1:])
    ]
    opposite = encoded.follow(inverse_edges, word[::-1])
    close(opposite, reverse[1][0].conj().T)
    repeat = opposite @ forward[1][0]
    close(repeat, relative[0])
    written_inverse = encoded.follow(inverse_edges[::-1], word[::-1])
    undo = written_inverse @ reverse[1][0] @ repeat
    close(undo, np.eye(3))
    return forward, reverse, relative, repeat, undo


def observe(rng, value, quadrature):
    return counts(
        rng, shared.detector(value, quadrature, False)[:2], CALIBRATION_SHOTS
    ).tolist()


def calibrate(rng, host, relative):
    mark, *clear = relative
    return {
        "coefficients": [
            observe(rng, np.trace(mark @ receiver(*plane)[0]["plus"]), "y")
            for plane in PLANES
        ],
        "clear_overlaps": [
            observe(rng, np.trace(operation @ host), "x") for operation in clear
        ],
    }


def read(rng, prep, terminal, failed, accepted, arm):
    _, misses, p_reach, source, tag, admission = prep
    launch = counts(rng, source, SHOTS)
    admitted = launch[:, 1, tag].copy()
    if arm == "axial":
        admitted = rng.binomial(admitted, 0.5)
    close(admission.sum(), 0.5)
    # All retained bins together exceed the floor used for conditional
    # rounding allowance in the observer reducer.
    assert p_reach * accepted > 1e-5
    probabilities = np.r_[
        misses.ravel(), p_reach * np.r_[failed, accepted * np.asarray(terminal)]
    ]
    return {
        "source": launch.tolist(),
        "admitted_by_source_sign": admitted.tolist(),
        "return": [counts(rng, probabilities, n).tolist() for n in admitted],
    }


def compare(rng, prep, host, word, route, zero_turn, arm):
    rho = prep[0]
    forward, reverse, relative, repeat, undo = route
    z, parts = shared.overlap((rho, host, host), forward, reverse)
    swapped, _ = shared.overlap((rho, host, host), reverse, forward)
    close(swapped, z.conjugate())
    close(np.imag(parts[1:]), 0)
    local_circular = [probabilities(rho, plane) @ [1, -1, 0] for plane in PLANES]
    mark = relative[0]
    coeff = [(mark[i, j] - mark[j, i]).real / 2 for i, j in PLANES]
    close(z.imag, np.dot(local_circular, coeff) * np.prod(parts[1:]).real)
    if arm in ("axial", "address_copy"):
        close(z.imag, 0)

    failed, accepted = shared.booking_failures(word)
    # Turning both arms off preserves the SWAP and sector success effects.
    # Copying the route flag preserves the accepted weight and removes its cross term.
    settings = {
        "route_x": (z, "x", False),
        "route_y": (z, "y", False),
        "swapped_y": (swapped, "y", False),
        "zero_turn_y": (zero_turn, "y", False),
        "addressed_path_y": (z, "y", True),
    }
    route_banks = {
        label: read(
            rng, prep, shared.detector(value, axis, tagged), failed, accepted, arm
        )
        for label, (value, axis, tagged) in settings.items()
    }
    # The marked port is addressed at the launch acceptance. The supplied
    # home interferometer has its own reference and does not require a tour.
    local_ops = {
        "parked": np.eye(3),
        "relative": repeat,
        "cubed": repeat @ repeat @ repeat,
        "undo": undo,
        "cubic_standard": CYCLE @ CYCLE @ CYCLE,
    }
    local = {name: complex(np.trace(op @ rho)) for name, op in local_ops.items()}
    home_banks = {
        name: {
            axis: read(rng, prep, shared.detector(v, axis, False), [], 1, arm)
            for axis in ("x", "y")
        }
        for name, v in local.items()
    }
    return {
        "route": route_banks,
        "home": home_banks,
        "computed": {
            "route": [z.real, z.imag],
            "reversed_y": swapped.imag,
            "cubed": [local["cubed"].real, local["cubed"].imag],
        },
    }


def moments(bins):
    array = np.asarray(bins).reshape(-1, 2).sum(axis=0)
    mean = float(array @ [1, -1] / array.sum())
    radius = counting_band(int(array.sum()))
    return mean, radius


def counting_band(n):
    return sqrt(2 * log(2 * FAMILY / 0.01) / n) + COUNT_ROUNDING


def return_moment(ledger):
    return moments(np.asarray(ledger["return"])[:, -4:])


def interval(center, allowance):
    return (max(-1, center - allowance), min(1, center + allowance))


def multiply(a, b):
    values = [u * v for u, v in product(a, b)]
    return min(values), max(values)


def decode(case, calibration, launch):
    y, radius = return_moment(case["route"]["route_y"])
    swapped, reverse_radius = return_moment(case["route"]["swapped_y"])
    assert abs(y + swapped) <= radius + reverse_radius
    cubed = [return_moment(case["home"]["cubed"][axis]) for axis in ("x", "y")]
    highest_visibility = sqrt(
        sum(min(1, abs(mean) + band) ** 2 for mean, band in cubed)
    )
    x3, scale = cubed[0]

    terms = [
        multiply(interval(*moments(coefficient)), band)
        for coefficient, band in zip(calibration["coefficients"], launch, strict=True)
    ]
    expected = tuple(sum(t) for t in zip(*terms, strict=True))
    for overlap in calibration["clear_overlaps"]:
        expected = multiply(expected, interval(*moments(overlap)))
    assert expected[0] <= y + radius and expected[1] >= y - radius
    for control in ("zero_turn_y", "addressed_path_y"):
        value, allowance = return_moment(case["route"][control])
        assert abs(value) <= allowance
    for control in ("undo", "parked", "cubic_standard"):
        assert return_moment(case["home"][control]["x"])[0] == 1
        control_y, allowance = return_moment(case["home"][control]["y"])
        assert abs(control_y) <= allowance
    for key, measured in (
        ("route", [return_moment(case["route"]["route_x"]), (y, radius)]),
        ("reversed_y", [(swapped, reverse_radius)]),
        ("cubed", cubed),
    ):
        aim = np.atleast_1d(case["computed"][key])
        assert all(
            abs(mean - target) <= band
            for (mean, band), target in zip(measured, aim, strict=True)
        )
    return {
        "y": [y, radius],
        "reversed_y": [swapped, reverse_radius],
        "forecast_y_interval": expected,
        "cube": cubed,
        "cube_x_deficit_lower": 1 - x3 - scale,
        "cube_visibility_deficit_lower": 1 - highest_visibility,
    }


def station(candidates, turns, neutral, sources, routes, seed):
    rng = np.random.default_rng(seed)
    clear = neutral[:3, 1]
    close(clear.imag, 0)
    host = np.outer(clear, clear.conj())
    calibrations = [calibrate(rng, host, route[2]) for route in routes]
    root = np.exp(2j * np.pi / 3)
    standard = np.array([1, root.conjugate(), root]) / np.sqrt(3)
    control = {}
    for repeat in (1, 3):
        z = np.vdot(standard, np.linalg.matrix_power(CYCLE, repeat) @ standard)
        close(z, root**repeat)
        control[repeat] = {axis: observe(rng, z, axis) for axis in ("x", "y")}
        for axis, target in zip(("x", "y"), (z.real, z.imag), strict=True):
            mean, allowance = moments(control[repeat][axis])
            assert abs(mean - target) <= allowance
    parked_forward = shared.routed(PORTS, ROUTE, (1, 1, 1))
    parked_reverse = shared.routed(PORTS, ROUTE[::-1], (1, 1, 1))
    close(parked_reverse[0], parked_forward[0])
    cases = []
    for origin, marked in candidates:
        data = {"origin": origin, "sources": {}}
        for arm in ARMS:
            prep = preparation(marked, neutral, sources, turns, arm)
            readings = [
                read(rng, prep, probabilities(prep[0], plane), [], 1, arm)
                for plane in PLANES
            ]
            intervals = []
            for ledger in readings:
                # The last three bins are the circular positive, negative and
                # complementary outcomes at the enrolled launch address.
                outcomes = np.asarray(ledger["return"])[:, -3:].sum(axis=0)
                mean = float((outcomes[0] - outcomes[1]) / outcomes.sum())
                band = counting_band(int(outcomes.sum()))
                intervals.append(interval(mean, band))
            rows = []
            for word, route, calibration in zip(
                WORDS, routes, calibrations, strict=True
            ):
                zero_turn, _ = shared.overlap(
                    (prep[0], host, host), parked_forward, parked_reverse
                )
                record = compare(rng, prep, host, word, route, zero_turn, arm)
                record["readout"] = decode(record, calibration, intervals)
                rows.append(record)
            data["sources"][arm] = {"launch": readings, "returns": rows}
        for upper, lower, axial, copied in zip(
            *(data["sources"][arm]["returns"] for arm in ARMS), strict=True
        ):
            y, error = upper["readout"]["y"]
            y_conj, conjugate_error = lower["readout"]["y"]
            assert abs(y + y_conj) <= error + conjugate_error
            for control in (axial, copied):
                null, allowance = control["readout"]["y"]
                assert abs(null) <= allowance
        cases.append(data)
    return {
        "seed": seed,
        "calibrations": calibrations,
        "cubic_standard_counts": control,
        "cases": cases,
    }


def run(center, topology):
    routes = [pulse(word) for word in WORDS]
    neutral, _, sources = held_release.source_laws()
    turns = {
        (k, sign): sum(
            held_release.law.seam_kraus(
                tuple(coherent_arrival.PORTS[p] for p in edge),
                0 if sign == 1 else np.sqrt(2),
            )
        )
        for (k, edge), sign in product(enumerate(coherent_arrival.PAIRS), (-1, 1))
    }
    candidates = [*held_release.level13(), *held_release.level202(center, topology)]
    return {
        "schema": "oph.mamenas-visser.ow22.emitted-return.v1",
        "source_sha256": {
            "design": digest(HERE / "DESIGN.md"),
            "instrument": digest(Path(__file__)),
            "emission_protocol": digest(Path(emission_eraser.__file__)),
            "emission_receipt": digest(emission_eraser.RECEIPT),
            "source": digest(Path(held_release.__file__)),
            "route": digest(Path(shared.__file__)),
            "center": digest(center),
            "topology": digest(topology),
        },
        "starts": SHOTS,
        "calibration_starts": CALIBRATION_SHOTS,
        "family": FAMILY,
        "return_words": WORDS,
        "route": ROUTE,
        "stations": [
            station(candidates, turns, neutral, sources, routes, seed) for seed in SEEDS
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("center", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    data = run(opts.center, opts.topology)
    body = (json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if opts.write:
        RECEIPT.write_bytes(gzip.compress(body, mtime=0))
    elif body != gzip.decompress(RECEIPT.read_bytes()):
        raise ValueError("Emitted return records differ from the deposited replay")
    print("Verified the emitted-source return and cubic controls.")


if __name__ == "__main__":
    main()
