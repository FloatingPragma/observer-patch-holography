"""Test support and custody of the original two-stock singlet on an open footprint."""

import argparse
from itertools import combinations
import json
from math import lcm
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import expm_multiply
from scipy.stats import beta
from sympy import Matrix

from ...openwave.row_01.collider_field import fixtures
from .rest_energy_release import bond_operator, energy_records

OUT = Path(__file__).with_name("stationary-pair.json")
PRIME = 1009
SHOTS = 1 << 24
DRAWS = np.random.default_rng
CLOCKS = (0, 1, 2, 4, 8)
TAIL = 0.01 / (2 * 48)


def add_rows(basis, new):
    for incoming in new:
        row = incoming.copy()
        for pivot in sorted(basis):
            if row[pivot]:
                row = (row - row[pivot] * basis[pivot]) % PRIME
        where = np.flatnonzero(row)
        if where.size:
            p = int(where[0])
            basis[p] = row * pow(int(row[p]), -1, PRIME) % PRIME


def visibility(hamiltonian, observed, size):
    """Compute observability over a prime field using exact integer operations."""
    scaled = hamiltonian.toarray() * 2
    assert np.array_equal(np.rint(scaled), scaled)
    h = np.asarray(scaled, dtype=np.int64)
    frontier = np.eye(size, dtype=np.int64)[observed]
    rows = {}
    ranks = []
    while len(rows) < size:
        add_rows(rows, frontier)
        ranks.append(len(rows))
        if len(rows) == size or (len(ranks) > 1 and ranks[-2] == ranks[-1]):
            break
        frontier = (h.T @ frontier.T).T % PRIME
    return ranks


def local_chart(f, cell_indices):
    slots = {c: 12 * k for k, c in enumerate(cell_indices)}
    edges = [
        (origin + a, origin + b)
        for origin in slots.values()
        for a, b in f["local_edges"]
    ]
    gateways_out = []
    for i, a, j, b in f["gateways"]:
        if i in slots and j in slots:
            edges.append((slots[i] + a, slots[j] + b))
        elif (i in slots) != (j in slots):
            if i in slots:
                gateways_out.append((slots[i] + a, j, b))
            else:
                gateways_out.append((slots[j] + b, i, a))
    assert len({v for _, j, b in gateways_out for v in [(j, b)]}) == len(gateways_out)
    return edges, sorted(gateways_out)


def support_check(f, region, n, odd):
    edges, outside = local_chart(f, region)
    vertices = set(x for x, _, _ in outside)
    states = list(combinations(range(12 * len(region)), n))
    boundary = [i for i, sites in enumerate(states) if vertices.intersection(sites)]
    c, x = bond_operator(states, edges, odd)
    ranks = visibility(8 * c + x, boundary, len(states))
    return {
        "stocks": n,
        "weak_sector": "singlet" if odd else "symmetric",
        "physical_ports": 12 * len(region),
        "configuration_dimension": len(states),
        "open_boundary_contacts": [list(x) for x in outside],
        "observability_ranks_modulo_1009": ranks,
        "full_rank_obstruction_to_exact_support": ranks[-1] == len(states),
    }


def compact_basis(edges, mouths):
    adjacent = np.eye(12, dtype=int)
    for a, b in edges:
        adjacent[a, b] = adjacent[b, a] = 1
    cols = Matrix(np.vstack([adjacent, np.eye(12, dtype=int)[mouths]])).nullspace()
    assert len(cols) == 2
    return np.column_stack(
        [np.array(v * lcm(*(a.q for a in v)), dtype=np.int64).ravel() for v in cols]
    )


def exact_pair_control(f, rng):
    partner = f["partner_index"]
    edges, outside = local_chart(f, [0, partner])
    first, second = (
        compact_basis(f["local_edges"], f["cells"][c]["mouths"]) for c in (0, partner)
    )
    words = list(combinations(range(24), 2))
    confined = np.zeros((len(words), 4), dtype=np.int64)
    for i, (a, b) in enumerate(words):
        if a < 12 <= b:
            confined[i] = np.outer(first[a], second[b - 12]).ravel()
    assert Matrix(confined).rank() == 4
    for odd in (False, True):
        c, x = bond_operator(words, edges, odd)
        scaled = np.asarray((16 * c + 2 * x).toarray(), dtype=np.int64)
        assert np.array_equal(scaled @ confined, 172 * confined)
    exterior_ports = {x for x, _, _ in outside}
    blocked = [i for i, w in enumerate(words) if exterior_ports.intersection(w)]
    assert not confined[blocked].any()
    native_launch = words.index((f["source_gateway"], 12 + f["partner_gateway"]))
    assert not confined[native_launch].any()
    q, _ = np.linalg.qr(confined)

    def inward_port(mouth, basis):
        adjacent = [
            b if a == mouth else a for a, b in f["local_edges"] if mouth in (a, b)
        ]
        return min(port for port in adjacent if basis[port].any())

    inward = words.index(
        (
            inward_port(f["source_gateway"], first),
            12 + inward_port(f["partner_gateway"], second),
        )
    )
    projection = q @ q[inward]
    acceptance = float(projection @ projection)
    assert abs(acceptance - 1 / 9) < 1e-12
    conditioned = abs(projection) ** 2 / acceptance
    receipts = []
    for t in CLOCKS:
        counts = rng.multinomial(SHOTS, conditioned / conditioned.sum())
        assert (
            sum(int(counts[i]) for i, w in enumerate(words) if not w[0] < 12 <= w[1])
            == 0
        )
        receipts.append(
            {
                "material_exposure": t,
                "cell0_port_counts": np.bincount(
                    [a for a, _ in words], weights=counts, minlength=24
                )[:12]
                .astype(int)
                .tolist(),
                "cell1_port_counts": np.bincount(
                    [b for _, b in words], weights=counts, minlength=24
                )[12:]
                .astype(int)
                .tolist(),
                "one_stock_at_each_original_cell": SHOTS,
                "counts_outside_birth_pair": 0,
            }
        )
    return {
        "exact_confined_basis_dimension": 4,
        "confined_integer_columns": [
            {"ports": list(w), "coefficients": row.tolist()}
            for w, row in zip(words, confined, strict=True)
            if row.any()
        ],
        "unmodified_gateway_launch_exact_overlap_squared": 0,
        "one_inward_swap_on_each_side_before_filtering": [
            list(words[native_launch]),
            list(words[inward]),
        ],
        "inward_launch_confinement_filter_acceptance": acceptance,
        "energy_above_vacant_exchange_and_contrast_reference": energy_records(
            86.0, rng
        ),
        "receipts_conditional_on_a_successful_filter": receipts,
        "terminal_trials_per_exposure": SHOTS,
    }


def measure_pair(f, rng):
    partner = f["partner_index"]
    # Include immediate exterior neighbours of both forming cells. Holding the
    # outermost bonds makes this a specified finite boundary control.
    medium = [0, partner]
    _, crossings = local_chart(f, medium)
    medium.extend(sorted({c for _, c, _ in crossings}))
    edges, _ = local_chart(f, medium)
    small_edges, _ = local_chart(f, [0, partner])
    sites = list(combinations(range(12 * len(medium)), 2))
    A, B = f["source_gateway"], 12 + f["partner_gateway"]
    assert tuple(sorted((A, B))) in [tuple(sorted(e)) for e in small_edges]
    start = np.zeros(len(sites), dtype=complex)
    start[sites.index((A, B))] = 1
    exited = np.array([sum(p >= 24 for p in s) for s in sites])
    ledger = {}
    for name, links in (("open", edges), ("closed", edges)):
        if name == "closed":
            links = [(a, b) for a, b in links if (a < 24) == (b < 24)]
        c, x = bond_operator(sites, links, True)
        h = 8 * c + x
        evolution = [start, *(expm_multiply(-1j * t * h, start) for t in CLOCKS[1:])]
        frames = []
        for t, v in zip(CLOCKS, evolution, strict=True):
            assert abs(np.linalg.norm(v) - 1) < 1e-10
            probabilities = np.bincount(exited, weights=abs(v) ** 2, minlength=3)
            counts = rng.multinomial(SHOTS, probabilities / probabilities.sum())
            out = int(counts[1] + counts[2])
            low = float(beta.ppf(TAIL, out, SHOTS - out + 1)) if out else 0.0
            high = (
                float(beta.ppf(1 - TAIL, out + 1, SHOTS - out)) if out < SHOTS else 1.0
            )
            frames.append(
                {
                    "material_exposure": t,
                    "counts_by_number_of_stocks_outside_birth_pair": counts.tolist(),
                    "fraction_with_any_stock_outside_joint_99": [low, high],
                }
            )
        ledger[name] = frames
    assert all(
        frame["counts_by_number_of_stocks_outside_birth_pair"][1:] == [0, 0]
        for frame in ledger["closed"]
    )
    assert any(
        x["counts_by_number_of_stocks_outside_birth_pair"][1] > 0
        for x in ledger["open"]
    )
    return {
        "original_occupied_ports": [A, B],
        "observation_cells": [f["cells"][c]["offset"] for c in medium],
        "terminal_detector_trials_per_exposure": SHOTS,
        "coherent_two_stock_weak_singlet": ledger,
    }


def run():
    seed = 202612031007
    rng = DRAWS(seed)
    panels = []
    for identity, f in fixtures():
        source = identity["birth"]["source_offset"]
        if source not in (1002002, 1431127786):
            continue
        checks = [
            {"region": region, **support_check(f, region, n, odd)}
            for region in ([0], [0, f["partner_index"]])
            for n, odd in ((1, False), (2, True), (2, False))
        ]
        # The one-material-stock chart has a previously certified compact
        # mode. A rank below the dimension here is a useful control.
        assert not checks[0]["full_rank_obstruction_to_exact_support"]
        assert all(
            checks[i]["observability_ranks_modulo_1009"][-1] == 272 for i in (4, 5)
        )
        panels.append(
            {
                **identity,
                "support_checks": checks,
                "receipts": measure_pair(f, rng),
                "four_stationary_two_cell_modes": exact_pair_control(f, rng),
            }
        )
    assert len(panels) == 2
    return {
        "scope": "Commissioned coherent release of the two weak stocks on the actual strict-birth ports, and an exact support test for the same exchange/contrast generator. The full native topological footprint and reconstructed inertial position are separate observables.",
        "seed": seed,
        "prime": PRIME,
        "panels": panels,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    d = json.loads(json.dumps(run(), allow_nan=False))
    if args.verify:
        assert d == json.loads(OUT.read_bytes())
        print(
            "Verified exact support-rank audit and matched two-stock detector records."
        )
    else:
        print(json.dumps(d, indent=2))
