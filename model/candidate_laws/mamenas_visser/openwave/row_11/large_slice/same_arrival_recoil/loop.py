"""Read a first negative sign and the remaining quiet branch on two LSS routes."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation.reference import X, Y, operators

from ....row_29.moving_reference import measure as cycle


HERE = Path(__file__).resolve().parent
SHOTS = 2**20
STOPS = (1, 4, 8, 16)
WINDINGS = (0, 1, -1, 2, -2)
SEEDS = (2026113613, 2026113617)
TOL = 2e-13
EVENTS = (
    "all_positive",
    "first_negative_gateway_first_endpoint",
    "first_negative_gateway_second_endpoint",
    "first_negative_internal_first_endpoint",
    "first_negative_internal_second_endpoint",
)
ROUTES = (
    ("full_zero_cycle.json", "full_observer_fragment.json.gz"),
    ("full_long_zero_cycle.json", "long_observer_fragment.json.gz"),
)


def winding_mode(size, winding):
    dimers = np.arange(size // 2)
    return np.repeat(np.exp(2j * np.pi * winding * dimers / len(dimers)), 2) / sqrt(size)


def quiet_and_first_negative(route, winding):
    size = len(route)
    gateways = np.array([a[0] != b[0] for a, b in zip(route, route[1:] + route[:1])])
    initial = winding_mode(size, winding)
    wave = initial.copy()
    scores = np.zeros((2 * max(STOPS), size), complex)
    eigenvalue = float(np.cos(np.pi * winding / (size // 2))**2)
    records = {}
    for layer in range(scores.shape[0]):
        for a in range(1 - layer % 2, size, 2):
            b = (a + 1) % size
            scores[layer, a] = (wave[a] - wave[b]) / 2
            wave[a] = wave[b] = (wave[a] + wave[b]) / 2
        if layer % 2 == 0:
            continue
        periods = (layer + 1) // 2
        if periods not in STOPS:
            continue
        np.testing.assert_allclose(wave, eigenvalue**periods * initial, atol=TOL, rtol=0)
        weights = abs(scores[:layer + 1])**2
        gateway = float(weights[:, gateways].sum())
        internal = float(weights[:, ~gateways].sum())
        quiet = float(np.vdot(wave, wave).real)
        probabilities = [quiet, gateway, gateway, internal, internal]
        np.testing.assert_allclose(sum(probabilities), 1, atol=TOL, rtol=0)
        records[periods] = {
            "quiet_phase": float(np.angle(np.vdot(initial, wave))),
            "probabilities": probabilities,
        }
    return records, scores, eigenvalue


def tensor_check(route, test):
    """Apply the full four-port instrument on an independently selected seam."""
    for pivot in range(1, len(route), 2):
        sites = [route[(pivot + offset) % len(route)] for offset in (-1, 0, 1, 2)]
        first, second = sorted(sites[1:3])
        unitary = sum(operators(first[1], second[1], 1))
        turning = np.linalg.norm(unitary - np.eye(6)) > 1e-6
        if (test == "gateway" and first[0] != second[0]) or (test == "turn" and turning):
            break
    else:
        raise ValueError(f"No seam for the {test} check in the first matching")
    readbacks = []
    for winding in (1, -1):
        mode = winding_mode(len(route), winding)
        amplitudes = np.asarray([mode[(pivot + offset) % len(route)] for offset in (-1, 0, 1, 2)])
        amplitudes /= np.linalg.norm(amplitudes)
        wave = np.zeros((6,) * 4, complex)
        for mark, amplitude in enumerate(amplitudes):
            rays = [Y if port == mark else X for port in range(4)]
            wave += amplitude * np.einsum("a,b,c,d->abcd", *rays)
        # A plus on each dimer gives the local incoming preparation. Compare
        # the present stocks across the named gate using the exact native turn.
        for a, b in ((0, 1), (2, 3)):
            wave = (wave + wave.swapaxes(a, b)) / 2
        minus = (wave - wave.swapaxes(1, 2)) / 2
        returned = np.einsum("ij,kl,ajlb->aikb", unitary, unitary, minus)
        scalar = (amplitudes[1] - amplitudes[2]) / 2
        clear, marked = unitary @ X, unitary @ Y
        expected = (
            np.einsum("a,b,c,d->abcd", X, marked, clear, X)
            - np.einsum("a,b,c,d->abcd", X, clear, marked, X)
        )
        np.testing.assert_allclose(returned, scalar * expected, atol=TOL, rtol=0)
        left = returned[:, 3:, :, :]
        right = returned[:, :, 3:, :]
        np.testing.assert_allclose(
            [np.vdot(outcome, outcome).real for outcome in (left, right)],
            abs(scalar)**2,
            atol=TOL,
            rtol=0,
        )
        readbacks.append(returned.ravel() / np.linalg.norm(returned))
    overlap = float(abs(np.vdot(*readbacks)))
    np.testing.assert_allclose(overlap, 1, atol=TOL, rtol=0)
    return {
        "test": test,
        "seam": [[str(owner), port] for owner, port in sites[1:3]],
        "nontrivial_turn": bool(turning),
        "conditional_terminal_ray_overlap": overlap,
    }


def run(protocol):
    cfg = sim.read_protocol(protocol)
    geometry = sim.certified_gateways(cfg, 202)
    stations = [np.random.default_rng(seed) for seed in SEEDS]
    results = []
    coordinates = len(ROUTES) * len(WINDINGS) * len(STOPS) * len(SEEDS) * len(EVENTS)
    radius = sqrt(log(2 * coordinates / 0.01) / (2 * SHOTS))
    difference = 0.
    for route_name, fragment_name in ROUTES:
        ids, reads = cycle.fragment_witness(cycle.HERE / fragment_name)
        route_file = cycle.HERE / route_name
        route = cycle.validate_loop(cfg, geometry, cycle.cycle_from_file(route_file))
        if any((reads[owner][0] >> port) & 1 for owner, port in route):
            raise ValueError("An enrolled route port is missing its archived clear herald")
        records = {}
        scores = {}
        for winding in WINDINGS:
            rows, scores[winding], eigenvalue = quiet_and_first_negative(route, winding)
            for row in rows.values():
                probabilities = np.asarray(row["probabilities"])
                row["counts"] = [
                    station.multinomial(SHOTS, probabilities / probabilities.sum()).tolist()
                    for station in stations
                ]
            records[winding] = {"quiet_word_eigenvalue": eigenvalue, "stops": rows}
        for winding in (1, 2):
            first, second = records[winding]["stops"], records[-winding]["stops"]
            np.testing.assert_allclose(
                np.vdot(winding_mode(len(route), winding), winding_mode(len(route), -winding)),
                0., atol=TOL, rtol=0,
            )
            np.testing.assert_allclose(abs(scores[winding]), abs(scores[-winding]), atol=TOL, rtol=0)
            for stop in STOPS:
                np.testing.assert_allclose(
                    first[stop]["probabilities"], second[stop]["probabilities"],
                    atol=TOL, rtol=0,
                )
                offset = np.asarray(first[stop]["counts"]) - np.asarray(second[stop]["counts"])
                difference = max(difference, float(np.max(abs(offset)) / SHOTS))
        results.append({
            "route_ports": len(route),
            "archive": ids,
            "route_sha256": sha256(route_file.read_bytes()).hexdigest(),
            "full_tensor_checks": [tensor_check(route, test) for test in ("gateway", "turn")],
            "records": records,
        })
    assert difference <= 2 * radius
    return {
        "schema": "oph.mamenas-visser.lss202.retained-charge-loop.v1",
        "protocol_sha256": sha256(protocol.read_bytes()).hexdigest(),
        "events": EVENTS,
        "shots_per_bank": SHOTS,
        "seeds": SEEDS,
        "simultaneous_count_coordinates": coordinates,
        "simultaneous_99_count_radius_per_original_start": radius,
        "maximum_observed_opposite_winding_bin_difference": difference,
        "results": results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.protocol)
    payload = json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    receipt = HERE / "loop.json"
    if args.write:
        receipt.write_text(payload)
    elif receipt.read_text() != payload:
        raise SystemExit("Level-202 charge loop differs")
    for loop in result["results"]:
        quiet = loop["records"][2]["stops"][16]["probabilities"][0]
        print(f"{loop['route_ports']} ports, winding 2 quiet after 16 periods: {quiet:.9g}")


if __name__ == "__main__":
    main()
