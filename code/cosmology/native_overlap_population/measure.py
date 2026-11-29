"""Check a native conversion inventory and predict retained-head profiles.

The 99-state calculations use the published seam operator. The population
examples are addressed native preparations with all complementary outcomes,
not autonomous cosmological evolution. Astronomical bounds additionally use
the explicitly stated isolated-energy-to-mass assignment.
"""

import argparse
from collections import deque
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.contrast_memory_spherical_v1 import law
from model.executable_model import federation
from cosmology.rar_deep_regime.individual_trail_budget import measure as sky

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
KAPPA = 8
CAP = Fraction(4 * KAPPA + 1, 12 * KAPPA)


def exact_operators():
    """Check the full 99-state identities over Q(sqrt(2)), at every kappa."""
    import sympy as sp

    w = sp.Matrix(law._write_pattern().tolist()) / sp.sqrt(2)
    p = w * w.T
    u = sp.BlockMatrix([[sp.zeros(9), w.T], [w, sp.eye(90) - p]]).as_explicit()
    r0, c0 = law._label_ops()
    g0 = sp.diag(
        sp.zeros(9), sp.kronecker_product((sp.eye(10) - sp.Matrix(r0)) / 2, sp.eye(9))
    )
    g1 = sp.diag(sp.zeros(9), sp.kronecker_product(sp.Matrix(c0), sp.eye(9)))
    double = sp.diag(*[int(a == 2) + int(b == 2) for a, b in law.SRC])
    doubles = sp.kronecker_product(sp.eye(11), double)
    head = sp.diag(
        *([0] * 9 + [int(abs(d) == 2) for _, d in law.LABELS for _ in law.SRC])
    )
    blank = sp.diag(*([1] * 9 + [0] * 90))
    h0, h1 = u * g0 * u, u * g1 * u

    def zero(m):
        return all(sp.expand(v) == 0 for v in m)

    checks = {
        "echo_unitary": zero(u * u - sp.eye(99)),
        "free_exchange_preserves_doubles": zero(h0 * doubles - doubles * h0),
        "free_contrast_preserves_doubles": zero(h1 * doubles - doubles * h1),
        "free_exchange_preserves_head_count": zero(h0 * head - head * h0),
        "free_contrast_preserves_head_count": zero(h1 * head - head * h1),
        "free_exchange_preserves_blank_sector": zero(h0 * blank - blank * h0),
        "free_contrast_preserves_blank_sector": zero(h1 * blank - blank * h1),
        "echo_preserves_doubles_plus_heads": zero(
            u * (doubles + head) - (doubles + head) * u
        ),
        "echo_changes_each_component": not zero(u * doubles - doubles * u),
    }
    assert all(checks.values())
    return {
        "dimension": 99,
        "field": "Q(sqrt(2))",
        "kappa": "all real values",
        "checks": checks,
    }


def operators():
    u = law.echo()
    h0, h1 = law.local_term_parts()
    h = h0 + KAPPA * h1
    free = expm(-1j * np.pi * h)
    c = np.array([0] * 9 + [int(abs(d) == 2) for _, d in law.LABELS for _ in law.SRC])
    d = np.tile([int(a == 2) + int(b == 2) for a, b in law.SRC], 11)
    np.testing.assert_allclose((d + c)[:, None] * u, u * (d + c)[None, :], atol=2e-13)
    return u, free, c, d


def outcomes(vector):
    """The complete sharp local load and memory instrument, without clipping."""
    prob = abs(vector) ** 2
    assert abs(prob.sum() - 1) < 5e-13
    rows = []
    for idx in np.flatnonzero(prob > 1e-20):
        memory, loads = divmod(int(idx), 9)
        a, b = law.SRC[loads]
        rows.append(
            {
                "memory": None if memory == 0 else list(law.LABELS[memory - 1]),
                "loads": [a, b],
                "probability": float(prob[idx]),
            }
        )
    return rows, float(prob[prob <= 1e-20].sum())


def path_to_remote(board):
    """Choose the lowest-address farthest port from a public adjacency census."""
    distance, parent = {0: 0}, {}
    todo = deque([0])
    while todo:
        i = todo.popleft()
        for j in board.neighbours[i]:
            if j not in distance:
                distance[j], parent[j] = distance[i] + 1, i
                todo.append(j)
    end = min(distance, key=lambda p: (-distance[p], p))
    path = [end]
    while path[-1]:
        path.append(parent[path[-1]])
    return list(reversed(path)), distance


def genealogy(board, path, distances, route, u, free, c, d):
    """Forecast source apertures using ordinary changes and boundary flux only."""
    load = np.ones(board.n, dtype=int)
    load[path[0]], load[path[-1]] = 2, 0
    initial = load.copy()
    clock = np.zeros(board.n, dtype=int)
    events = []
    if route == "double_outward":
        moves = list(zip(path[:-2], path[1:-1]))
        collision = (path[-2], path[-1])
    else:
        moves = list(zip(path[:1:-1], path[-2:0:-1]))
        collision = (path[0], path[1])
    radii = list(range(distances[path[-1]] + 1))
    flux = np.zeros(len(radii))

    def add(a, b, gate, kind):
        before = load[[a, b]].copy()
        vector = gate[:, law.SRC.index(tuple(before))]
        rows, omitted = outcomes(vector)
        # Every complementary coin outcome has the same ordinary load word.
        words = {tuple(row["loads"]) for row in rows}
        assert len(words) == 1
        after = np.array(next(iter(words)))
        load[[a, b]] = after
        change = (after == 2).astype(int) - (before == 2).astype(int)
        j = float(change[0] - change[1]) / 2
        for k, radius in enumerate(radii):
            flux[k] += (int(distances[a] <= radius) - int(distances[b] <= radius)) * j
        clock[[a, b]] += 1
        events.append(
            {
                "owners": [a, b],
                "owner_clock_counts": clock[[a, b]].tolist(),
                "kind": kind,
                "before_loads": before.tolist(),
                "after_loads": after.tolist(),
                "double_current_to_first": j,
                "complete_local_outcomes": rows,
                "omitted_roundoff_probability": omitted,
            }
        )
        return vector

    for a, b in moves:
        add(a, b, free, "native_full_exchange_no_write")
    vector = add(*collision, u, "native_echo_write")
    assert np.all(load == 1)
    source_count = float((abs(vector) ** 2) @ c)
    assert abs(source_count - 1) < 5e-13
    b0 = np.array(
        [
            sum(initial[p] == 2 for p in range(board.n) if distances[p] <= r)
            for r in radii
        ]
    )
    bt = np.array(
        [sum(load[p] == 2 for p in range(board.n) if distances[p] <= r) for r in radii]
    )
    predicted = b0 - bt + flux
    # This independently interrogates the actual final head from the99-state output.
    a, b = collision
    measured = np.array(
        [
            (int(distances[a] <= r) + int(distances[b] <= r)) / 2 * source_count
            for r in radii
        ]
    )
    np.testing.assert_allclose(predicted, measured, atol=5e-13, rtol=0)
    erased = u @ vector
    erasure_count = float((abs(erased) ** 2) @ c)
    np.testing.assert_allclose(erased, np.eye(99)[:, law.SRC.index((2, 0))], atol=5e-13)
    return {
        "events": events,
        "initial_load_word": initial.tolist(),
        "final_load_word": load.tolist(),
        "source_seam": list(collision),
        "radii_in_shared_adjacency_hops": radii,
        "ordinary_initial_double_census": b0.tolist(),
        "ordinary_final_double_census": bt.tolist(),
        "ordinary_boundary_current": flux.tolist(),
        "forecast_head_profile_from_ordinary_records": predicted.tolist(),
        "held_head_census": measured.tolist(),
        "erasure_head_probability": erasure_count,
        "final_source_total": source_count,
    }


def census_control(u, free, c, d):
    initial = np.eye(99)[:, law.SRC.index((2, 0))]
    half = (np.eye(99) - 1j * u) / np.sqrt(2)
    first = half @ initial
    unread = half @ first
    # QND contrast census keeps both outcomes and removes their coherence.
    parts = [first * c, first * (1 - c)]
    censused = sum(float((abs(half @ part) ** 2) @ c) for part in parts)
    source = float((abs(first) ** 2) @ c)
    ordinary = float((abs(first) ** 2) @ d)
    assert abs(source + ordinary - 1) < 5e-13
    return {
        "half_echo_head_probability": source,
        "half_echo_no_write_probability": 1 - source,
        "two_half_echoes_unread_head_probability": float((abs(unread) ** 2) @ c),
        "two_half_echoes_with_intermediate_complete_census": censused,
        "no_echo_moving_control_head_probability": float(
            (abs(free @ initial) ** 2) @ c
        ),
        "interpretation": "The native gate changes formation; a QND intermediate census changes a later echo. Genealogies are retained outcomes, not histories assigned to unread coherence.",
    }


def astronomy():
    meta, groups = sky.catalogue()
    selected, tally = sky.select(meta, groups)
    cap = {"native_births": {"cap": float(CAP)}}
    rows = {}
    for name, good in selected.items():
        rows[name] = {
            key: sky.bound(good[-1], meta[name], box, cap)
            for key, box in sky.BOXES.items()
        }
    counts = {
        key: sum(row[key]["q_required_min"] > float(CAP) for row in rows.values())
        for key in sky.BOXES
    }
    # The >=1.278 floor is rounded downward from the existing free-ruler comparison.
    cosmic = json.loads((ROOT.parent / "openwave/astronomical_budget.json").read_text())
    lower = cosmic["flat"]["source_fraction_floor"]
    mass_ratio_needed = 2 * lower
    primordial = Fraction(48, 33) * Fraction(639, 500) - Fraction(1, 2)
    return {
        "interpretation": "Conditional isolated-energy-to-mass attachment: each ordinary load has mass48, each evacuated contrast-two head has mass<=33, all additional positive cold source is in these heads, no uncounted reservoir or primordial head population, and the extra field is spherical at the measured outer orbit.",
        "native_zero_primordial_head_cap_exact": str(CAP),
        "galaxy_sample": "The existing118 bulgeless SPARC outer-ring cohort, with unchanged cuts and nuisance boxes; known public data, retrospective.",
        "selection": tally,
        "excluded_outer_orbits": counts,
        "galaxies": rows,
        "flat_cosmic_extra_per_baryon_floor": lower,
        "minimum_head_to_ordinary_load_mass_ratio_if_no_primordial_heads": mass_ratio_needed,
        "primordial_head_count_per_load_required_at_mass33_and_conservative_floor1p278": str(
            primordial
        ),
        "free_curvature_extra_floor": cosmic["free_curvature"]["source_fraction_floor"],
        "nonclaim": "Counts do not identify native modular K with gravitational stress. Initial heads, other source components, interaction energy, a different physical mass dictionary or a different cosmological branch require their own derivation.",
    }


def fingerprints():
    paths = [
        Path(__file__),
        HERE / "DESIGN.md",
        Path(law.__file__),
        ROOT / "model/executable_model/carrier.py",
        Path(sky.__file__),
        sky.sparc.DATA / "table1.dat",
        sky.sparc.DATA / "table2.dat",
        ROOT.parent / "openwave/astronomical_budget.json",
    ]
    return {
        str(path.relative_to(ROOT.parent)): sha256(path.read_bytes()).hexdigest()
        for path in paths
    }


def run():
    u, free, c, d = operators()
    boards = []
    for level in (0, 1, 2):
        board = federation(level)
        path, distance = path_to_remote(board)
        routes = {
            name: genealogy(board, path, distance, name, u, free, c, d)
            for name in ("double_outward", "vacancy_inward")
        }
        assert (
            routes["double_outward"]["initial_load_word"]
            == routes["vacancy_inward"]["initial_load_word"]
        )
        assert (
            routes["double_outward"]["final_load_word"]
            == routes["vacancy_inward"]["final_load_word"]
        )
        assert (
            routes["double_outward"]["held_head_census"]
            != routes["vacancy_inward"]["held_head_census"]
        )
        boards.append(
            {"cells": board.cells, "ports": board.n, "route": path, "histories": routes}
        )
    return {
        "scope": "Finite native addressed preparations; no3D continuum, common metric, physical mass identification or autonomous galaxy formation follows from these counts.",
        "execution": "Exact99-state algebra overQ(sqrt(2)); complete numerical Born columns, deterministic native transport and the coherent two-half-echo control. No sampled histories or physical laboratory acquisition.",
        "native_identity": exact_operators(),
        "boards": boards,
        "census_and_changed_gate_controls": census_control(u, free, c, d),
        "astronomical_energy_attachment": astronomy(),
        "sha256": fingerprints(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write",
        action="store_true",
        help="explicitly regenerate the deposited result",
    )
    args = parser.parse_args()
    result = run()
    path = HERE / "results.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        stored = json.loads(path.read_text())
        assert result == stored, (
            "Result differs from the deposited receipt; explicit regeneration is required"
        )
    print(
        "Native99-state conserved conversion inventory:",
        all(result["native_identity"]["checks"].values()),
    )
    for board in result["boards"]:
        print(
            f"{board['cells']} cells: same initial/final ordinary words; source born at hop0–1 or hop{len(board['route']) - 2}–{len(board['route']) - 1}, predicted from independent ordinary flux."
        )
    a = result["astronomical_energy_attachment"]
    print(
        "Conditional energy-attachment cap", a["native_zero_primordial_head_cap_exact"]
    )
    print(
        "Excluded outer orbits in the fixed118-galaxy cohort:",
        a["excluded_outer_orbits"],
    )
    print("Flat free-ruler cosmic floor:", a["flat_cosmic_extra_per_baryon_floor"])


if __name__ == "__main__":
    main()
