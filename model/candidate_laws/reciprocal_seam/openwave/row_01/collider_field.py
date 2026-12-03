"""Test a source phase with independent weak and colour Ramsey probes at named material ports."""

import argparse
import gzip
from collections import deque
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import expm_multiply

from ..row_26.level13_material_probe import exchange, graph, labeled_generator

HERE = Path(__file__).resolve().parent
TILE = HERE.parent / "row_12/submission_preparation/source/compact-cells.json.gz"
SOURCE13 = HERE.parent / "row_19/level13-collider.json"
OUT = HERE / "collider-field.json"
CHARGES = (1 / 3, 1 / 3, 1 / 3, -1)
SHOTS = 1 << 30
ANGLES = (0.15, 0.60)
EXPOSURES = (0, 1, 2, 4, 8, 12, 16)


def finite(x):
    return round(float(x), 10)


def xy(z):
    return [finite(z.real), finite(z.imag)]


def fixtures():
    registered = json.loads(gzip.decompress(TILE.read_bytes()))
    for panel in json.loads(SOURCE13.read_bytes())["measurements"]:
        yield {"board": "l13", "birth": panel["birth"]}, panel["fixture"]
    for panel in registered["cases"]:
        if panel["board"] == "l202":
            yield (
                {"board": "l202", "birth": panel["formation"]},
                {
                    "cells": panel["cells"],
                    "gateways": panel["gateways"],
                    "local_edges": registered["internal"],
                    "partner_index": panel["partner_cell"],
                    "source_gateway": panel["source"]["gateway"],
                    "partner_gateway": panel["partner"]["gateway"],
                    "partner_internal_port": panel["partner"][
                        "adjacent_sensitive_port"
                    ],
                },
            )


def distances(adj, starts):
    distance = {k: 0 for k in starts}
    todo = deque(starts)
    while todo:
        i = todo.popleft()
        for j in adj[i]:
            if j not in distance:
                distance[j] = distance[i] + 1
                todo.append(j)
    return distance


def detectors(f, adj, ends):
    distance = distances(adj, ends)
    cells = [set() for _ in range(len(adj) // 12)]
    for i, neighbors in enumerate(adj):
        cells[i // 12].update(j // 12 for j in neighbors if j // 12 != i // 12)
    cell_distance = distances(cells, (0, f["partner_index"]))
    locations = [12 * f["partner_index"] + f["partner_internal_port"]]
    for ring in range(1, max(cell_distance.values()) + 1):
        choices = [i for i in distance if cell_distance[i // 12] == ring]
        locations.append(
            min(
                choices,
                key=lambda i: (distance[i], f["cells"][i // 12]["offset"], i % 12),
            )
        )
    return locations, distance, cell_distance


def quadratures(z, rng):
    ps = (1 + np.array(xy(z))) / 2
    assert np.max(np.abs(ps - 0.5)) <= 0.500000001
    return [int(rng.binomial(SHOTS, np.clip(p, 0, 1))) for p in ps]


def phase_word(charge, angle):
    return np.array([1, -np.exp(-1j * charge * angle)]) / np.sqrt(2)


def read_panel(M, occupations, free, weights, gen, angle):
    values = np.zeros(5, complex)
    for k, p in enumerate(weights):
        v = phase_word(gen[k], angle)
        same = np.vdot(v, M @ v)
        other = (same + free) / 2
        for j in range(4):
            values[j] += p * (same if j == k else other)
        values[4] += p * (1 - abs(occupations @ v) ** 2)
    return values


def run_fixture(f, radius, rng, direct=False):
    adj = graph(f, radius)
    size = len(adj)
    ends = [f["source_gateway"], 12 * f["partner_index"] + f["partner_gateway"]]
    assert ends[1] in adj[ends[0]]
    loc, dist, cell_dist = detectors(f, adj, ends)
    H, _ = exchange(adj, 1)
    H2, basis = exchange(adj, 2)
    one = np.eye(size)[:, ends + loc]
    two = np.zeros((len(basis), 2 * len(loc)))
    if direct:
        HD, dbasis = labeled_generator(adj)
        ordered = np.zeros((len(dbasis), 2))
    for n, d in enumerate(loc):
        for k, p in enumerate(ends):
            two[basis[tuple(sorted((d, p)))], 2 * n + k] = 1
            if direct and n == 0:
                ordered[dbasis[d, p], k] = 1
    result = []
    instruments = (
        ("weak_birth_Q", [0, 0, 0, 1], CHARGES),
        ("four_species_Q", [0.25] * 4, CHARGES),
        ("four_species_wrong_axis", [0.25] * 4, (1, -1, 0, 0)),
    )
    for t in EXPOSURES:
        U = expm_multiply(-1j * t * H, one) if t else one
        V = expm_multiply(-1j * t * H2, two) if t else two
        if direct:
            UD = expm_multiply(-1j * t * HD, ordered) if t else ordered
        for n, d in enumerate(loc):
            occupied = [i for i in range(size) if i != d]
            others = [basis[tuple(sorted((d, i)))] for i in occupied]
            M = U[occupied, :2].conj().T @ V[others, 2 * n : 2 * n + 2]
            free = U[d, n + 2]
            if direct and n == 0:
                raw = U[occupied, :2].conj().T @ UD[[dbasis[d, i] for i in occupied]]
                assert np.allclose(raw, (M + np.eye(2) * free) / 2, atol=1e-10)
            runs = {}
            for name, weights, axis in instruments:
                # The only dependence on the source phase is its first harmonic.
                # Evaluating each label at +/- pi/2 with a unit source charge
                # gives the exact derivative, then multiply by its actual charge.
                deriv = np.zeros(5, complex)
                for k, p in enumerate(weights):
                    unit = np.eye(4)[k]
                    delta = read_panel(
                        M, U[d, :2], free, unit, (1,) * 4, np.pi / 2
                    ) - read_panel(M, U[d, :2], free, unit, (1,) * 4, -np.pi / 2)
                    deriv += p * axis[k] * delta / 2
                if name == "four_species_Q":
                    assert np.allclose(
                        deriv[:4], -deriv[3] * np.array(CHARGES), atol=1e-11
                    )
                    assert abs(deriv[4]) < 1e-11
                if name == "weak_birth_Q":
                    assert np.allclose(deriv[3], 2 * deriv[0], atol=1e-11)
                baseline = read_panel(M, U[d, :2], free, weights, axis, 0)
                samples = []
                for angle in ANGLES:
                    plus = read_panel(M, U[d, :2], free, weights, axis, angle)
                    minus = read_panel(M, U[d, :2], free, weights, axis, -angle)
                    samples.append(
                        {
                            "angle": angle,
                            "plus_XY_counts": [quadratures(x, rng) for x in plus],
                            "minus_XY_counts": [quadratures(x, rng) for x in minus],
                            "half_difference": [xy(x) for x in (plus - minus) / 2],
                        }
                    )
                runs[name] = {
                    "derivative": [xy(x) for x in deriv],
                    "unchanged": [xy(x) for x in baseline],
                    "phase_slope": [
                        finite((x / z).imag) if abs(z) > 1e-9 else None
                        for x, z in zip(deriv, baseline)
                    ],
                    "counts": samples,
                }
            result.append(
                {
                    "t": t,
                    "receiver": f["cells"][d // 12]["offset"],
                    "port": d % 12,
                    "port_distance_to_nearest_emitting_mouth": dist[d],
                    "gateways_to_nearest_source_station": cell_dist[d // 12],
                    "runs": runs,
                }
            )
    return result


def measure():
    rng = np.random.default_rng(2026120241)
    outputs = []
    for i, (identity, f) in enumerate(fixtures()):
        outputs.append(
            {
                **identity,
                "panel": run_fixture(f, 2, rng),
                "radius3_control": run_fixture(f, 3, rng) if i in (0, 2) else None,
            }
        )
    # Independent ordered-pair solver on the small two-ring native aperture.
    _, f = next(fixtures())
    run_fixture(f, 2, np.random.default_rng(4), direct=True)
    panels = [
        row
        for fixture in outputs
        for key in ("panel", "radius3_control")
        for row in (fixture[key] or [])
    ]
    tests = len(panels) * 3 * len(ANGLES) * 5 * 2
    # Hoeffding on the difference of two independent Bernoulli sample means.
    bound = float(np.sqrt(np.log(2 * tests / 0.01) / SHOTS))
    witnesses = []
    for fixture in outputs:
        checks = []
        for row in fixture["radius3_control"] or fixture["panel"]:
            if row["t"] == 0:
                continue
            arm = row["runs"]["four_species_Q"]["counts"][-1]
            signed = (
                np.array(arm["plus_XY_counts"]) - np.array(arm["minus_XY_counts"])
            ) / SHOTS
            # Three colour tags should have the opposite signed contrast to the lower weak tag.
            opposed = any(
                abs(signed[3, k]) > bound
                and all(signed[3, k] * a < 0 and abs(a) > bound for a in signed[:3, k])
                for k in (0, 1)
            )
            checks.append(
                {
                    "station": row["receiver"],
                    "hops": row["gateways_to_nearest_source_station"],
                    "exposure": row["t"],
                    "all_three_colours_opposed_to_lower": opposed,
                    "lower_XY": list(map(finite, signed[3])),
                }
            )
        witnesses.append(
            {"source": fixture["birth"]["source_offset"], "checks": checks}
        )
    return {
        "shots_each_quadrature_and_sign": SHOTS,
        "seed": 2026120241,
        "input_sha256": [
            sha256(raw).hexdigest() for raw in (gzip.decompress(TILE.read_bytes()), SOURCE13.read_bytes())
        ],
        "species_order": [
            "colour_0",
            "colour_1",
            "colour_2",
            "weak_lower",
            "neutral_upper",
        ],
        "scope": "Fresh coherently exposed equal-load collider. Signed common electric phase at one source mouth. Remote local Ramsey probe is issued at the receiving port. Source label is unobserved by that probe. The uniform four-species emitter and electric pulse are commissioned.",
        "fixtures": outputs,
        "joint_99_percent_bound_on_each_signed_count_difference": bound,
        "signed_count_comparisons": tests,
        "charge_contrast_witnesses": witnesses,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = measure()
    if args.verify:
        if json.loads(json.dumps(data)) != json.loads(OUT.read_bytes()):
            raise ValueError("Electromagnetic source readouts differ")
        print(
            "Verified six indexed sources, blind receiver quadratures and the ordered-label control."
        )
    else:
        print(json.dumps(data, separators=(",", ":"), allow_nan=False))
