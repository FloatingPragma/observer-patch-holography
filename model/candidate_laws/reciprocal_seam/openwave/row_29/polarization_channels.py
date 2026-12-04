"""Transport two independent pulse contrasts through a three-arm opening of the Level 202 camera."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

import networkx as nx
import numpy as np
from sympy import Matrix, Rational, eye, zeros

from ..receipts import matches
from ..row_04.local_visibility import aperture
from ..row_04.phase_domain import APERTURE_SHA256, require
from .aperture_spectrum import boundary, spectrum
from .finite_pulse import STEP, edge, sides
from .material_readout import incident_field
from .spatial_carrier import DONOR, HOME, ScreenChart, camera_charts, prepare_wave, source


OUT = Path(__file__).with_name("polarization-channels.json")
CONTRASTS = ((1, -1, 0), (0, 1, -1))
WAITS = 16


def select_arms(faces, edges):
    """Longest three induced arms among lexicographically first geodesics on this aperture."""
    c = boundary(edges, faces)
    gram = c.T @ c
    np.fill_diagonal(gram, 0)
    require(np.max(abs(gram)) == 1, "Several shared seams between elementary faces")
    graph = nx.from_numpy_array(gram)
    best = None
    for hub in graph:
        # Sorted insertion into the BFS frontier fixes the first geodesic independently of path multiplicity.
        paths = {hub: ()}
        frontier = [hub]
        for p in frontier:
            for q in sorted(graph[p]):
                if q not in paths:
                    paths[q] = (*paths[p], q)
                    frontier.append(q)
        start = 1 if best is None else len(best[1]) + 1
        for length in range(start, max(map(len, paths.values())) + 1):
            paths_at_distance = sorted(p for p in paths.values() if len(p) == length)
            for arms in combinations(paths_at_distance, 3):
                nodes = [hub, *(i for arm in arms for i in arm)]
                if len(set(nodes)) == len(nodes) and graph.subgraph(nodes).number_of_edges() == 3 * length:
                    best = (hub, *arms)
                    break
    require(best is not None, "No three-arm opening")
    return best, gram


def orient_arms(faces, selected, gram):
    hub, *arms = selected
    signs = {hub: 1}
    for path in arms:
        p = hub
        for i in path:
            signs[i] = -int(gram[p, i]) * signs[p]
            p = i
    return {i: faces[i] if s == 1 else tuple(reversed(faces[i])) for i, s in signs.items()}


def local_readers(rings):
    """A private rim seam reads the enclosing magnetic word through its own signed increment."""
    counts = Counter(edge(a, b) for face in rings.values() for a, b in sides(face))
    return {i: min((e for e in sides(face) if counts[edge(*e)] == 1), key=lambda e: edge(*e))
            for i, face in rings.items()}


def booked_fields(chart, rings, patterns):
    """Use the same parked stock, charge references and circuit operations as the spatial phase reader."""
    opening = ScreenChart(chart.edges, rings, chart.charge_paths)
    parked, stocks, routes, refs = source(opening)
    fields = {label: prepare_wave(opening, parked, stocks, routes, weights) for label, weights in patterns.items()}
    return parked, fields, refs


def shared_momentum(faces, spatial, selected):
    """Compare radial phases with the chart addresses at the three primitive hub displacements."""
    hub, *arms = selected
    positions = {frozenset(ring): pos for pos, ring in spatial.faces.items()}
    center = positions[frozenset(faces[hub])]
    steps = []
    for arm in arms:
        neighbor = positions[frozenset(faces[arm[0]])]
        steps.append(tuple(a - b for a, b in zip(neighbor, center, strict=True)))
    require(tuple(map(sum, zip(*steps, strict=True))) == (0, 0), "First radial directions do not sum to zero")
    # At shell spacing q = m*pi/(L+1), the sum of three independently chosen
    # signed radial increments has phase (±1±1±1)*m in units pi/(L+1).
    # A character of the observed translations must map a zero displacement to one.
    period = 2 * (len(arms[0]) + 1)
    residues = [sorted({s*m % period for s in (-3, -1, 1, 3)}) for m in range(1, len(arms[0]) + 1)]
    return {"hub_screen_address": center, "primitive_spokes": steps, "phase_denominator_per_turn": period,
            "possible_phase_sums_modulo_one_turn_by_mode": residues}


def radial_kick(x):
    """Face Gram restricted to one sum-zero branch contrast, with both boundary values zero."""
    padded = [0, *x, 0]
    return [6 * v - padded[j] - padded[j + 2] for j, v in enumerate(x)]


def radial_series(profile, waits):
    previous = [0] * len(profile)
    current = [-v for v in radial_kick(profile)]  # B1 = -3h K w, h=1/3.
    for _ in range(waits):
        yield current
        following = [2*v - STEP**2 * kick - before
                     for v, kick, before in zip(current, radial_kick(current), previous, strict=True)]
        previous, current = current, following


def infer_radial_operator(history):
    """Fit the free recurrence to the first L+1 observed snapshots, then predict the rest."""
    snapshots = [Matrix(row) for row in history]
    length = snapshots[0].rows
    states = Matrix.hstack(*snapshots[:length])
    require(states.rank() == length, "The radial impulse misses a spatial direction")
    h = Rational(STEP)
    preceding = [zeros(length, 1), *snapshots[:-1]]
    advances = [(2*y - x - z) / h**2 for x, y, z in
                zip(preceding[:length], snapshots[:length], snapshots[1:length + 1], strict=True)]
    inferred = Matrix.hstack(*advances) * states.inv()
    before, last = snapshots[length - 1:length + 1]
    for held in snapshots[length + 1:]:
        before, last = last, 2 * last - h**2 * inferred * last - before
        require(last == held, "The measured radial operator missed a held snapshot")
    return inferred


def read_opening(chart, spatial):
    require(chart.gateways[HOME, DONOR] == (49, 24, 18, -3), "Different charged herald")
    selected, gram = select_arms(chart.faces, chart.edges)
    hub, *arms = selected
    rings = orient_arms(chart.faces, selected, gram)
    readers = local_readers(rings)
    length = len(arms[0])
    point = [1] + [0] * (length - 1)
    standing = [(0, 1, 0, -1)[r % 4] for r in range(1, length + 1)]
    require(radial_kick(standing) == [6*v for v in standing], "Quarter-turn mode fails the terminal boundary")
    profiles = {"localized": point, "quarter_turn": standing}
    patterns = {}
    for name, profile in profiles.items():
        for j, contrast in enumerate(CONTRASTS):
            patterns[name, j] = {i: sign * w for arm, sign in zip(arms, contrast, strict=True)
                                 for i, w in zip(arm, profile, strict=True) if sign and w}
    patterns["common", 0] = {arm[0]: 1 for arm in arms}
    parked, fields, refs = booked_fields(spatial, rings, patterns)
    forecasts = {label: list(radial_series(profile, WAITS)) for label, profile in profiles.items()}
    first, common = {}, []
    shell_history = [[], []]
    for t in range(1, WAITS + 1):
        previous = {label: {i: f.read(*seam) - parked.read(*seam) for i, seam in readers.items()}
                    for label, f in fields.items()}
        for field in [parked, *fields.values()]:
            field.step(STEP)
        measured = {}
        for label, f in fields.items():
            readings = {i: (f.read(*s) - parked.read(*s) - previous[label][i]) / STEP for i, s in readers.items()}
            require(all(v == f._magnetic[rings[i]] - parked._magnetic[rings[i]] for i, v in readings.items()),
                    "Successive local seam words differ from the integrated face contrast")
            name, j = label
            if name == "common":
                common.append(str(readings[hub]))
                continue
            require(readings[hub] == 0, "Contrast drove the common hub")
            for arm, weight in zip(arms, CONTRASTS[j], strict=True):
                predicted = forecasts[name][t - 1]
                require([readings[i] for i in arm] == [weight * v for v in predicted],
                        "Radial transfer differs from the native observer readings")
            measured[label] = readings
        for j in range(2):
            # The first nonzero branch of each input contrast has coefficient +1.
            shell_history[j].append([measured["localized", j][i] for i in arms[j]])
        for r in range(length):
            if r in first:
                continue
            matrix = []
            for j in range(2):
                v = [measured["localized", j][arm[r]] for arm in arms]
                matrix.append([v[0]-v[1], v[1]-v[2]])
            det = matrix[0][0]*matrix[1][1] - matrix[0][1]*matrix[1][0]
            if det:
                first[r] = {"shell": r + 1, "wait": t, "launch_by_receiver_contrast": [list(map(str, row)) for row in matrix],
                            "determinant": str(det)}
    require(len(first) == length and Fraction(common[0]) == 3, "Unresolved propagated pair or common-mode control")
    k1, k2 = map(infer_radial_operator, shell_history)
    require(k1 == k2 and k1 == Matrix(length, length, lambda r, s: 6*int(r == s) - int(abs(r-s) == 1)),
            "The two reconstructed operators differ from the radial boundary")
    # K - 4I is the strictly positive Dirichlet difference form (with zero end values).
    d = Matrix(length + 1, length, lambda r, s: int(r == s) - int(r == s+1))
    require(k1 - 4*eye(length) == d.T*d and d.rank() == length, "The radial threshold differs")
    return {"hub": hub, "arms_from_hub": arms, "selection": "first longest induced triple of first shortest paths",
            "source": [HOME, DONOR, 49], "positive_third_references": refs,
            "field_shift_through_booked_material": incident_field(spatial, tuple(rings.values())),
            "radial_phase_on_native_screen_translations": shared_momentum(chart.faces, spatial, selected),
            "private_seams": [[i, *readers[i]] for i in rings], "field_step": str(STEP), "waits": WAITS,
            "branch_contrasts": CONTRASTS, "first_independent_pulse_readings": list(first.values()),
            "radial_operator_from_each_contrast": {"fit_waits": [1, length + 1], "held_waits": [length + 2, WAITS],
                "characteristic_coefficients": list(map(int, k1.charpoly().all_coeffs())),
                "positive_dirichlet_difference_above_eigenvalue": 4},
            "standing_mode_profile": standing, "standing_mode_gram_eigenvalue": 6,
            "standing_mode_cosine_per_step": str(1 - 3 * STEP**2),
            "held_standing_seam_response_at_wait_16_on_first_shell": str(forecasts["quarter_turn"][-1][0]),
            "common_launch_hub_at_first_update": common[0]}


def result():
    chart = aperture()
    camera, charts = camera_charts()
    return {"aperture_sha256": APERTURE_SHA256, "manifest_sha256": camera["manifest_sha256"],
            "booked_three_arm_opening": read_opening(chart, charts["archived_enrollment"]),
            "complete_apertures": spectrum(chart)}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    evidence = result()
    if args.verify:
        require(matches(OUT, evidence), "Different polarization records")
        print("Verified the transported branch contrasts, frequency multiplicities and field step controls.")
    else:
        print(json.dumps(evidence, indent=2))
