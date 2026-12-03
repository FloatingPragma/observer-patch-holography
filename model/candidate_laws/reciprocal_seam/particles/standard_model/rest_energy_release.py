"""Open the held bonds on an archived cell and compare rest-energy assignments."""

import argparse
from itertools import combinations
import json
from math import log, pi, sqrt
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import expm_multiply

from ...openwave.row_01.collider_field import fixtures
from .composite_inertia import LEPTONS, SHOTS, TIMES, ramsey, reordering

OUT = Path(__file__).with_name("rest-energy-release.json")
BRANCHES = ((1, False), (2, False), (2, True), (3, False), (4, False))
TIMES_AFTER_OPENING = (1, 4, 12)
ENERGY_DIVISOR = 64
CHEMISTRY_SHOTS = 1 << 26
# The count intervals below use a single bound over both charts and all readouts.
PHASE_ERROR = np.arcsin(sqrt(2) * sqrt(2 * log(2 * 5000 / 0.01) / SHOTS))
ENERGY_ERROR = float(ENERGY_DIVISOR * PHASE_ERROR / TIMES[-1])


def geometry(fixture):
    full = nx.Graph(fixture["local_edges"])
    top = fixture["partner_gateway"]
    bottom = next(v for v, d in nx.shortest_path_length(full, top).items() if d == 3)
    a, b = set(full[top]), set(full[bottom])
    cross = nx.Graph((x, y) for x in a for y in full[x] if y in b)
    ordered = [min(a)]
    while len(ordered) < 10:
        ordered.append(min(set(cross[ordered[-1]]) - set(ordered)))
    assert cross.has_edge(ordered[0], ordered[-1])
    labels = ordered + [top, bottom]
    full = nx.relabel_nodes(full, {p: i for i, p in enumerate(labels)})
    rotation = {i: (i + 2) % 10 if i < 10 else i for i in full}
    assert set(map(frozenset, full.edges)) == {
        frozenset([rotation[a], rotation[b]]) for a, b in full.edges
    }
    cycle = [(i, (i + 1) % 10) for i in range(10)]
    added = sorted(
        {tuple(sorted(e)) for e in full.edges} - {tuple(sorted(e)) for e in cycle}
    )
    return labels, cycle, added, rotation


def bond_operator(states, edges, odd):
    """Separate the raw occupancy and signed swap instruments."""
    index = {state: i for i, state in enumerate(states)}
    contrasts, rows, cols, values = [], [], [], []
    for i, state in enumerate(states):
        word = set(state)
        diagonal = count = 0
        for a, b in edges:
            if (a in word) != (b in word):
                count += 1
                diagonal += 0.5
                swapped = tuple(b if p == a else a if p == b else p for p in state)
                rows.append(i)
                cols.append(index[tuple(sorted(swapped))])
                values.append(-0.5 * reordering(swapped, odd))
            elif odd and a in word:
                diagonal += 1
        contrasts.append(count)
        rows.append(i)
        cols.append(i)
        values.append(diagonal)
    x = coo_matrix((values, (rows, cols)), shape=(len(states), len(states))).tocsr()
    assert (x - x.T).nnz == 0
    return diags(contrasts), x


def basis(states, rotation, odd, j):
    index = {state: i for i, state in enumerate(states)}
    seen, rows, cols, values = set(), [], [], []
    column = 0
    k = 2 * pi * j / 5
    for initial in states:
        if initial in seen:
            continue
        path, state, sign = [], initial, 1
        while state not in seen:
            seen.add(state)
            path.append((index[state], sign))
            rotated = tuple(rotation[x] for x in state)
            sign *= reordering(rotated, odd)
            state = tuple(sorted(rotated))
        assert state == initial
        if abs(sign * np.exp(-1j * k * len(path)) - 1) > 1e-10:
            continue
        for i, (row, parity) in enumerate(path):
            rows.append(row)
            cols.append(column)
            values.append(parity * np.exp(-1j * k * i) / sqrt(len(path)))
        column += 1
    return coo_matrix((values, (rows, cols)), shape=(len(states), column)).tocsr()


def energy_records(energy, rng):
    read, clicks = ramsey(energy / ENERGY_DIVISOR, rng)
    measured = read * ENERGY_DIVISOR
    assert abs(measured - energy) < ENERGY_ERROR
    return {
        "phase_energy": measured,
        "radius": float(ENERGY_ERROR),
        "xy_clicks": clicks,
    }


def bond_records(wave, operators, sizes, rng):
    data = []
    for operator, edges in zip(operators, sizes, strict=True):
        mean = expected_of(wave, operator)
        clicks = int(rng.binomial(CHEMISTRY_SHOTS, np.clip(mean / edges, 0, 1)))
        data.append(
            {
                "guide_bonds": edges,
                "bright": clicks,
                "trials": CHEMISTRY_SHOTS,
                "sum_estimate": edges * clicks / CHEMISTRY_SHOTS,
            }
        )
    return data


def follow_branch(n, odd, cycle, added, rotation, j, rng):
    states = list(combinations(range(12), n))
    c0, x0 = bond_operator(states, cycle, odd)
    c1, x1 = bond_operator(states, added, odd)
    h0, h1 = 8 * c0 + x0, 8 * c1 + x1
    projector = basis(states, rotation, odd, j)
    p0, p1 = [(projector.conj().T @ h @ projector).toarray() for h in (h0, h1)]
    # The original guide was prepared with the two held poles vacant.
    equator = (
        projector.conj().T @ diags([float(max(s) < 10) for s in states]) @ projector
    )
    permitted = np.flatnonzero(equator.diagonal().real > 0.5)
    e0, vectors = np.linalg.eigh(p0[np.ix_(permitted, permitted)])
    start = np.zeros(p0.shape[0], complex)
    start[permitted] = vectors[:, 0]
    end = start
    min_overlap = 1.0
    for strength in np.linspace(0.0, 1.0, 33)[1:]:
        energy, vectors = np.linalg.eigh(p0 + strength * p1)
        _, groups = np.unique(np.round(energy, 9), return_inverse=True)
        components = vectors.conj().T @ end
        same_tag = np.bincount(groups, weights=abs(components) ** 2)
        keep = groups == np.argmax(same_tag)
        overlap = float(abs(components[keep]) @ abs(components[keep]))
        min_overlap = min(min_overlap, overlap)
        end = vectors[:, keep] @ components[keep] / sqrt(overlap)
    before = projector @ start
    after = projector @ end
    # Resolve a degenerate eigenspace by its combined weight in the sudden readout.
    unique, inverse = np.unique(np.round(energy, 9), return_inverse=True)
    weights = np.bincount(inverse, weights=abs(vectors.conj().T @ start) ** 2)
    order = np.argsort(weights)[::-1][:3]
    weights = np.clip(weights, 0, 1)
    c = expected_of(after, c0 + c1)
    x = expected_of(after, x0 + x1)
    e = float(energy[keep][0])
    assert abs(8 * c + x - e) < 1e-9
    assert np.linalg.norm((h0 + h1) @ after - e * after) < 1e-9
    stationarity = None
    if n == 1:
        # The released one-stock instrument is independently 40 plus half
        # the icosahedral graph Laplacian.
        h_ico = 40 * np.eye(12)
        for a, b in cycle + added:
            v = np.eye(12)[a] - np.eye(12)[b]
            h_ico += np.outer(v, v) / 2
        assert np.max(abs(h_ico - (h0 + h1).toarray())) < 1e-12
        stationarity = float(np.linalg.eigvalsh(h_ico)[0])
        assert abs(stationarity - 40) < 1e-12
    meters = (c0, x0, c1, x1)
    sizes = (len(cycle), len(cycle), len(added), len(added))
    record = {
        "j": j,
        "held_guide": energy_records(float(e0[0]), rng),
        "released_line": energy_records(e, rng),
        "lowest_released_line": float(energy[0]),
        "lowest_released_line_phase": energy_records(float(energy[0]), rng),
        "independent_one_stock_full_graph_ground": stationarity,
        "minimum_successive_line_selection_overlap": float(min_overlap),
        "sudden_energy_mean": expected_of(before, h0 + h1),
        "sudden_energy_stddev": float(
            np.linalg.norm((h0 + h1) @ before - expected_of(before, h0 + h1) * before)
        ),
        "strongest_sudden_lines": [
            [float(unique[i]), float(weights[i]), int(rng.binomial(SHOTS, weights[i]))]
            for i in order
        ],
        "counts_per_spectral_test": SHOTS,
        "released_site_energy_terms": {
            "equator_contrast": 8 * expected_of(after, c0),
            "equator_exchange": expected_of(after, x0),
            "opened_contrast": 8 * expected_of(after, c1),
            "opened_exchange": expected_of(after, x1),
        },
        "bond_records_order_contrast_odd_then_opened_contrast_odd": {
            "vacuum": [0, 0, 0, 0],
            "at_sudden_opening": bond_records(before, meters, sizes, rng),
            "at_selected_line": bond_records(after, meters, sizes, rng),
        },
    }
    return record, (states, after)


def cross_gateway(n, odd, cycle, added, home, rng):
    states = list(combinations(range(24), n))
    lookup = {word: i for i, word in enumerate(states)}
    on_cell = cycle + added
    edges = on_cell + [(a + 12, b + 12) for a, b in on_cell] + [(10, 22)]
    c, x = bond_operator(states, edges, odd)
    h = 8 * c + x
    start = np.zeros(len(states), complex)
    for word, value in zip(*home, strict=True):
        start[lookup[word]] = value
    across = np.array([sum(i >= 12 for i in word) for word in states])
    at_gateway = np.array([10 in word for word in states])
    source_gateway_occupancy = float(np.sum(abs(start[at_gateway]) ** 2))
    if source_gateway_occupancy < 1e-20:
        _, off = bond_operator(states, [(10, 22)], odd)
        assert np.linalg.norm(off @ start) < 1e-9
    counts = []
    for t in TIMES_AFTER_OPENING:
        wave = expm_multiply(-1j * t * h, start)
        assert abs(np.linalg.norm(wave) - 1) < 1e-9
        probabilities = np.bincount(across, weights=abs(wave) ** 2, minlength=n + 1)
        arrivals = rng.multinomial(SHOTS, probabilities / probabilities.sum())
        counts.append(
            {"exposure": t, "partner_stock_counts_0_through_n": arrivals.tolist()}
        )
    stop = expected_of(start, h)
    assert abs(expected_of(wave, h) - stop) < 1e-6
    return {
        "counts_per_exposure": SHOTS,
        "closed_gateway_partner_arrivals": 0,
        "vacuum_partner_arrivals": 0,
        "probability_source_touched_gateway_at_release": source_gateway_occupancy,
        "open_gateway_initial_energy": stop,
        "arrivals": counts,
    }


def rotated_control(cycle, added, preparation, rng):
    """Rotate the source using local detector support, keeping the receiving seam fixed."""
    words, wave = preparation
    cell = nx.Graph(cycle + added)
    graphs = nx.algorithms.isomorphism.GraphMatcher(cell, cell)
    weights = [
        sum(abs(wave[i]) ** 2 for i, w in enumerate(words) if k in w) for k in cell
    ]
    target = list(cell)[int(np.argmax(weights))]
    mapping = next(r for r in graphs.isomorphisms_iter() if r[target] == 10)
    lookup = {w: i for i, w in enumerate(words)}
    moved = np.zeros_like(wave)
    for w, amplitude in zip(words, wave, strict=True):
        routed = tuple(mapping[k] for k in w)
        moved[lookup[tuple(sorted(routed))]] = reordering(routed, True) * amplitude
    c, x = bond_operator(words, cycle + added, True)
    assert abs(expected_of(wave, 8 * c + x) - expected_of(moved, 8 * c + x)) < 1e-9
    return {
        "source_chart_permutation": mapping,
        "arrival": cross_gateway(2, True, cycle, added, (words, moved), rng),
    }


def expected_of(wave, operator):
    return float(np.vdot(wave, operator @ wave).real)


def compare_equations(rows, phase_reader):
    values = {}
    for name, row in rows.items():
        zero = row["sectors"][0]
        terms = zero["released_site_energy_terms"]
        values[name] = {
            "held_creation_gap": zero["held_guide"]["phase_energy"],
            "contrast_only": terms["equator_contrast"] + terms["opened_contrast"],
            "exchange_only": terms["equator_exchange"] + terms["opened_exchange"],
            "sudden_mean": zero["sudden_energy_mean"],
            "selected_released_gap": zero["released_line"]["phase_energy"],
            "lowest_released_gap": zero["lowest_released_line"],
        }
    # A nonnegative common linear combination of energy channels lies between the
    # individual ratios so long as the anchor channel is strictly positive.
    rules = list(values["singlet_pair"])
    fits = {}
    for anchor in ("single", "singlet_pair", "triplet_pair"):
        z0, z1 = [
            rows[anchor]["sectors"][i][phase_reader]["phase_energy"] for i in (0, 1)
        ]
        speed_squared = (z1 - z0) * (z1 + z0) / (2 * pi / 5) ** 2
        c2lo = ((z1 - ENERGY_ERROR) ** 2 - (z0 + ENERGY_ERROR) ** 2) / (
            2 * pi / 5
        ) ** 2
        c2hi = ((z1 + ENERGY_ERROR) ** 2 - (z0 - ENERGY_ERROR) ** 2) / (
            2 * pi / 5
        ) ** 2
        comparisons = {}
        for rule in rules:
            ref = values[anchor][rule]
            if ref <= 1e-10:
                continue
            tests = []
            for name, energies in values.items():
                gap = energies[rule]
                if gap <= 1e-10:
                    continue
                for j in (1, 2):
                    if (name, j) == (anchor, 1):
                        continue
                    if c2lo <= 0:
                        continue
                    current = rows[name]["sectors"][j][phase_reader]["phase_energy"]
                    zero = rows[name]["sectors"][0][phase_reader]["phase_energy"]
                    impulse = (2 * pi * j / 5) ** 2
                    lo_gap, hi_gap = gap - ENERGY_ERROR, gap + ENERGY_ERROR
                    lower = c2lo * impulse
                    upper = c2hi * impulse
                    predicted = [
                        lower / (sqrt(hi_gap**2 + lower) + hi_gap),
                        upper / (sqrt(lo_gap**2 + upper) + lo_gap),
                    ]
                    measured = [
                        current - zero - 2 * ENERGY_ERROR,
                        current - zero + 2 * ENERGY_ERROR,
                    ]
                    tests.append(
                        {
                            "branch": name,
                            "j": j,
                            "predicted_phase_shift_interval": predicted,
                            "measured_phase_shift_interval": measured,
                            "agrees_within_phase_resolution": predicted[0]
                            <= measured[1]
                            and measured[0] <= predicted[1],
                        }
                    )
            comparisons[rule] = {
                "conditional_masses_MeV_per_c2": {
                    name: LEPTONS[0] * e[rule] / ref for name, e in values.items()
                },
                "held_out_recoil": tests,
            }
        fits[anchor] = {
            "one_point_speed_squared": speed_squared,
            "speed_squared_interval": [c2lo, c2hi],
            "positive_speed_resolved": c2lo > 0,
            "rules": comparisons,
        }
    return values, fits


def run():
    rng = np.random.default_rng(2026120303)
    panels = []
    for identity, fixture in list(fixtures())[:2]:
        labels, cycle, added, rotation = geometry(fixture)
        rows = {}
        for n, odd in BRANCHES:
            branch = (
                ("single", "triplet_pair", "triple", "quartet")[n - 1]
                if not odd
                else "singlet_pair"
            )
            outputs = [
                follow_branch(n, odd, cycle, added, rotation, j, rng) for j in (0, 1, 2)
            ]
            rows[branch] = {
                "stocks": n,
                "sectors": [panel for panel, _ in outputs],
                "same_tag_open_gateway": cross_gateway(
                    n, odd, cycle, added, outputs[0][1], rng
                ),
            }
            if odd:
                # Independent draw stream preserves comparability with the other arms.
                rows[branch]["rotated_preparation_control"] = rotated_control(
                    cycle,
                    added,
                    outputs[0][1],
                    np.random.default_rng(5100 + len(panels)),
                )
        energy, comparisons = compare_equations(rows, "released_line")
        _, lowest_comparisons = compare_equations(rows, "lowest_released_line_phase")
        panels.append(
            {
                **identity,
                "local_native_port_labels": labels,
                "extra_bonds_opened": added,
                "sectors_and_detector_records": rows,
                "energy_equations_in_guide_units": energy,
                "calibrations": comparisons,
                "separately_prepared_lowest_line_calibrations": lowest_comparisons,
            }
        )
    return {
        "scope": "Fresh commissioned held guide, reopened native cell and two-cell gateway tests on registered birth geometries. C5 label is angular quasi-momentum in the cell. Spectral branching and capture do not prove a free relativistic particle.",
        "absolute_exposure_divisor": ENERGY_DIVISOR,
        "phase_exposures": TIMES,
        "simulated_copies_per_quadrature": SHOTS,
        "simultaneous_energy_radius": float(ENERGY_ERROR),
        "panels": panels,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.loads(json.dumps(run(), allow_nan=False))
    if args.verify:
        saved = json.loads(OUT.read_bytes())
        # Degenerate eigenspaces can acquire arbitrary vector phases across BLAS builds.
        assert result == saved
        print(
            "Verified station spectra, observer phase counts and same-tag gateway captures."
        )
    else:
        print(json.dumps(result, indent=2))
