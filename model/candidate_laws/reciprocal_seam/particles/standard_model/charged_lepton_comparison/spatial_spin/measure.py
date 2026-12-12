"""Check charge-conditioned exchange and disconnection of a calibrated negative pair.

From the RER root, run .venv/bin/python -B -m
model.candidate_laws.reciprocal_seam.particles.standard_model.charged_lepton_comparison.spatial_spin.measure
"""

import argparse
from collections import deque
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import factorial, pi
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm
import sympy as sp

from .....electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from .....openwave.row_04.local_visibility import aperture, camera_records
from .....openwave.row_04.released_phase import field_word
from model.experiments.joined_seam.replay import KAPPA, VACANT, WEAK_UP, WEAK_DOWN

HERE = Path(__file__).resolve().parent
DOWN, UP = WEAK_DOWN, WEAK_UP
STAR = ((0, 1), (0, 2), (0, 3))
DOUBLE_STAR = STAR + ((1, 4), (1, 5))
HUB_OPEN = ((0, 1), (0, 2))
TIMES = (1 / 3, 1.0, pi / 2, pi)
MONITORS = 4096
DECAY = Fraction(199, 200)


def switch(w, a, b):
    after = list(w)
    after[a], after[b] = w[b], w[a]
    return tuple(after)


def occupied(w):
    return tuple(i for i, code in enumerate(w) if code == DOWN)


def graph_for(edges):
    g = nx.Graph(edges)
    assert nx.is_tree(g) and max(dict(g.degree()).values()) <= 3
    return g


def signed_inventory(graph, sites, neutral):
    """Assign off-path sites to their inward neighbour, interiors to themselves."""
    path = nx.shortest_path(graph, *sites)
    slots = {v: [] for v in graph}
    for v in path[1:-1]:
        slots[v].append(v)
    for v in set(graph) - set(path):
        nearest = min(path, key=lambda x: nx.shortest_path_length(graph, v, x))
        owner = nx.shortest_path(graph, v, nearest)[1]
        slots[owner].append(v)
    assert all(len(slot) == graph.degree(v) - 1 for v, slot in slots.items())
    forks = [sorted(slot) for slot in slots.values() if len(slot) == 2]
    # A degree-two vertex can carry any singleton. Here it carries a vacancy.
    signs = {}
    for orientation in product((0, 1), repeat=len(forks)):
        word = [VACANT] * len(graph)
        for i in sites:
            word[i] = DOWN
        for r, pair in zip(orientation, forks, strict=True):
            word[pair[r]] = neutral
        signs[tuple(word)] = (-1) ** sum(orientation)
    return signs


def routes(edges, initial):
    """Explore all labeled histories by finite-state closure, no path length cutoff."""
    graph = graph_for(edges)
    start = tuple(range(len(graph)))
    visited, queue = {start: ()}, deque([start])
    while queue:
        positions = queue.popleft()
        for i, (a, b) in enumerate(edges):
            if (positions[a] in initial) == (positions[b] in initial):
                continue
            after = switch(positions, a, b)
            if after not in visited:
                visited[after] = visited[positions] + (i,)
                queue.append(after)
    return {
        p: word
        for p, word in visited.items()
        if {p[i] for i in initial} == set(initial)
    }, len(visited)


def overlap(coefficients, positions):
    norm2 = sum(a * a for a in coefficients.values())
    return Fraction(
        sum(
            a * coefficients.get(tuple(word[p] for p in positions), 0)
            for word, a in coefficients.items()
        ),
        norm2,
    )


def history_checks():
    tables = {}
    for name, edges in (
        ("one_fork", STAR),
        ("spare_beyond_C", STAR + ((3, 4),)),
        ("two_forks", DOUBLE_STAR),
    ):
        graph = graph_for(edges)
        for initial in [(1,), (1, 2)]:
            loaded = signed_inventory(graph, (1, 2), UP)
            if len(initial) == 1:
                loaded = {w[:2] + (VACANT,) + w[3:]: s for w, s in loaded.items()}
            bare = dict.fromkeys(loaded, 1)
            first_only = {
                tuple(w[:4]) + (0,) * (len(w) - 4): (-1) ** int(w[0] != UP)
                for w in loaded
            }
            closed, count = routes(edges, initial)
            rows = []
            for permutation, word in closed.items():
                exchanged = permutation[1] == 2
                signed = overlap(loaded, permutation)
                assert signed == (-1 if exchanged else 1)
                assert overlap(bare, permutation) == 1
                if len(initial) == 1:
                    assert permutation == tuple(range(len(graph)))
                rows.append(
                    {
                        "shortest_word_edge_indices": word,
                        "origin_permutation": permutation,
                        "charged_origins_exchanged": exchanged,
                        "all_forks": int(signed),
                        "first_fork_only": int(overlap(first_only, permutation)),
                    }
                )
            tables[f"{name}_{len(initial)}_negative"] = {
                "edges": edges,
                "reachable_origin_permutations": count,
                "closed": rows,
            }
    # The same path through an unprepared second fork returns the opposite sign.
    assert {
        r["first_fork_only"]
        for r in tables["two_forks_2_negative"]["closed"]
        if r["charged_origins_exchanged"]
    } == {-1, 1}
    return tables


def electric_arms(word, start, edges, baseline):
    # A rooted edge flux is fixed by the electric readings on its distal subtree.
    graph = graph_for(edges)
    values = []
    for (a, b), entry in zip(edges, baseline, strict=True):
        graph.remove_edge(a, b)
        subtree = nx.node_connected_component(graph, b)
        shift = sum(CHARGE_THIRDS[start[k]] - CHARGE_THIRDS[word[k]] for k in subtree)
        values.append(entry + shift)
        graph.add_edge(a, b)
    return tuple(values)


def generator(edges, start, arms, gain=KAPPA):
    """Return the exact integer matrix 18 H in calibrated exchange units."""
    words = sorted(set(permutations(start)))
    indices = {w: i for i, w in enumerate(words)}
    h = np.zeros((len(words), len(words)), dtype=np.int64)
    fields = {w: electric_arms(w, start, edges, arms) for w in words}
    for i, w in enumerate(words):
        flux = fields[w]
        h[i, i] = sum(x * x for x in flux)
        for k, (a, b) in enumerate(edges):
            changed = switch(w, a, b)
            term = swap_term(w[a], w[b], flux[k])
            assert (term.left, term.right, term.amplitude) == (
                changed[a],
                changed[b],
                1,
            )
            after = list(flux)
            after[k] = term.flux
            assert tuple(after) == fields[changed]
            h[i, i] += 9 + 18 * gain * int((w[a] == VACANT) != (w[b] == VACANT))
            h[indices[changed], i] -= 9
    assert np.array_equal(h, h.T)
    return words, h


def propagate(h, v, t):
    matrix = h / 18
    values, basis = np.linalg.eigh(matrix)
    evolved = basis @ (np.exp(-1j * t * values) * (basis.T @ v))
    other = expm(-1j * t * matrix) @ v
    np.testing.assert_allclose(evolved, other, atol=1e-11)
    return evolved


def probabilities(h, v, target, sector=None):
    result = []
    normalized = v / np.linalg.norm(v)
    for t in TIMES:
        after = propagate(h, normalized, t)
        p = float(np.linalg.norm(after[target]) ** 2)
        row = {"exposure": round(t, 12), "joint_charge_probability": round(p, 12)}
        if sector is not None:
            dimension = np.dot(sector[:, 0], sector[:, 0])
            kept = np.linalg.norm(sector.T @ after) ** 2 / dimension
            assert -1e-11 <= kept <= 1 + 1e-11
            row["lost_signed_background_probability"] = round(
                max(0.0, float(1 - kept)), 12
            )
        result.append(row)
    return result


def column(words, amplitudes):
    return np.array([amplitudes.get(w, 0) for w in words], dtype=np.int64)


def hub_herald(base):
    # Start after the strict repair and a single displacement into the other
    # leaf. The hub is still vacant. No route flags enter this comparison.
    start = (0, DOWN, UP)
    words, h = generator(HUB_OPEN, start, (base + 3, base))
    initial = column(words, {start: 1, (0, UP, DOWN): -1})
    target = [i for i, w in enumerate(words) if w[0] == DOWN]
    reflection = [words.index(switch(w, 1, 2)) for w in words]
    assert np.array_equal(h[np.ix_(reflection, reflection)], h)
    assert np.array_equal(initial[reflection], -initial)
    assert np.count_nonzero((h @ initial)[target]) == 2
    settings = probabilities(h, initial, target)
    amp = propagate(h, initial / np.sqrt(2), TIMES[0])[target]
    assert abs(amp[0] + amp[1]) < 1e-12
    return {
        "neutral_leaf_flux": base,
        "negative_hub_readings": settings,
        "conditional_neutral_exchange_sign": -1,
    }


def sector_matrix(words, edges):
    graph = graph_for(edges)
    encoded = np.stack(
        [
            column(words, signed_inventory(graph, pair, UP))
            for pair in combinations(range(len(graph)), 2)
        ],
        axis=1,
    )
    norm2 = encoded[:, 0] @ encoded[:, 0]
    assert np.array_equal(encoded.T @ encoded, norm2 * np.eye(encoded.shape[1]))
    return encoded


def invariant_dimension(h, encoded):
    # The largest invariant subspace in the proposed alternating sector.
    h, encoded = sp.Matrix(h), sp.Matrix(encoded)
    norm2 = encoded[:, 0].dot(encoded[:, 0])
    kept = encoded.T * h * encoded
    outside = norm2 * h * encoded - encoded * kept
    power, measurements = outside, outside
    for _ in range(encoded.cols):
        updated = power * kept
        enlarged = measurements.col_join(updated)
        if enlarged.rank() == measurements.rank():
            break
        power, measurements = updated, enlarged
    return encoded.cols - outside.rank(), encoded.cols - measurements.rank()


def exposure_test(native, length, gain):
    edges = STAR if length == 4 else DOUBLE_STAR
    start = tuple(native["armed"]["core"][:length])
    arms = tuple(native["armed"]["arms"][: len(edges)])
    words, h = generator(edges, start, arms, gain)
    encoded = sector_matrix(words, edges)
    released = column(words, signed_inventory(graph_for(edges), (1, 2), UP))
    target = [i for i, w in enumerate(words) if occupied(w) == (0, 3)]
    survives_one, survives_all = invariant_dimension(h, encoded)
    return {
        "sharp_words": len(words),
        "signed_sector_dimension": encoded.shape[1],
        "closed_to_first_order": survives_one,
        "closed_at_all_exposures": survives_all,
        "readings": probabilities(h, released, target, encoded),
    }


def exact_contraction(h, dark, target, denominator=18):
    """Certify a finite survival bound using integer Taylor numerators.

    P is the hub-negative projector. On vectors perpendicular to dark in P,
    Q exp(-iH) P must have squared minimum gain above the requested bound. Test its
    Gram matrix as a quadratic form, including the omitted Taylor tail.
    """
    order = 64
    mat = sp.Matrix(h) - denominator * 17 * sp.eye(len(h))
    radius = max(sum(abs(x) for x in mat.row(j)) for j in range(len(h))) / denominator
    assert radius <= 12
    # Shifting by 17 I drops a common phase. Both recurrences below are exact.
    power = sp.eye(len(h))
    real, imag = sp.eye(len(h)), sp.zeros(len(h))
    for j in range(1, order + 1):
        power = mat * power
        real = (denominator * j) * real + (1, 0, -1, 0)[j % 4] * power
        imag = (denominator * j) * imag + (0, -1, 0, 1)[j % 4] * power
    denom = factorial(order) * denominator**order
    tail = Fraction(12 ** (order + 1), factorial(order + 1)) / (
        1 - Fraction(12, order + 2)
    )
    assert (2 + tail) * tail < Fraction(1, 100000)
    other = [i for i in range(len(h)) if i not in target]
    basis = sp.Matrix(dark[target]).T.nullspace()
    directions = sp.Matrix.hstack(*basis)
    r = real.extract(other, target) * directions
    s = imag.extract(other, target) * directions
    # Sylvester on the real form includes complex test vectors. The rational
    # margin 1/100000 is larger than the full operator error of L†L.
    loss_units = {18: 500, 36: 480}[denominator]
    real_part = 100000 * (r.T * r + s.T * s) - (loss_units + 1) * denom**2 * (
        directions.T * directions
    )
    imaginary = 100000 * (r.T * s - s.T * r)
    gram = real_part.row_join(-imaginary).col_join(imaginary.row_join(real_part))
    assert gram == gram.T
    minors = [gram[:j, :j].det(method="domain-ge") > 0 for j in range(1, gram.rows + 1)]
    assert all(minors)
    return {
        "monitor_exposure": 1,
        "integer_Taylor_order": order,
        "norm_tail_upper_bound": str(tail),
        "positive_leading_minors": len(minors),
        "squared_orthogonal_survival_bound": str(1 - Fraction(loss_units, 100000)),
    }


def charge_monitor(native):
    start = tuple(native["armed"]["core"][:4])
    arms = tuple(native["armed"]["arms"][:3])
    assert arms == (1, 1, -2)
    words, h = generator(STAR, start, arms)
    at_hub = [i for i, w in enumerate(words) if w[0] == DOWN]
    outside = [i for i in range(len(words)) if i not in at_hub]
    forbidden = sp.Matrix(h[np.ix_(outside, at_hub)])
    nullspace = forbidden.nullspace()
    assert len(nullspace) == 1
    dark = np.zeros(len(words), dtype=np.int64)
    dark[at_hub] = np.array(nullspace[0], dtype=np.int64).ravel()
    assert np.array_equal(h @ dark, 171 * dark)
    assert (sp.Matrix(h) - 171 * sp.eye(len(words))).rank() == len(words) - 1
    for a, b in combinations((1, 2, 3), 2):
        assert all(
            dark[words.index(switch(w, a, b))] == -dark[i] for i, w in enumerate(words)
        )
    monitor = exact_contraction(h, dark, at_hub)
    # Repeat at the printed c4 electric gain. All three neutral leaves
    # have the same reference. Their squared readings are permutation invariant.
    squares = [sum(x * x for x in electric_arms(w, start, STAR, arms)) for w in words]
    assert all(squares[i] == 9 for i in at_hub)
    printed = 2 * h - np.diag(squares)
    assert np.array_equal(printed @ dark, 333 * dark)
    c4 = exact_contraction(printed, dark, at_hub, 36)
    assert Fraction(monitor["squared_orthogonal_survival_bound"]) == DECAY
    assert 5 * Fraction(c4["squared_orthogonal_survival_bound"]) ** MONITORS < Fraction(
        1, 50000000
    )
    # A lower at A is moved to the hub. Read which neutral was at H to
    # demonstrate that no initial relative phase is required.
    sharp = switch(start, 0, 1)
    initial = column(words, {sharp: 1})
    assert (initial @ dark) ** 2 == 1 and dark @ dark == 6
    assert all(occupied(words[i])[0] == 0 for i in at_hub)
    step = expm(-1j * h / 18)
    keep = step[np.ix_(at_hub, at_hub)]
    kept = np.linalg.matrix_power(keep, MONITORS) @ initial[at_hub]
    survival = np.linalg.norm(kept) ** 2
    # The accepted component orthogonal to the dark ray has squared norm
    # at most 5/6 (199/200)^n. Unitary release preserves the eigendirection.
    contamination = 5 * DECAY**MONITORS
    assert contamination < Fraction(1, 100000000)
    assert abs(survival - 1 / 6) <= float(contamination) / 6 + 1e-11
    # B is tested **after** the full hub conditioning. Move H back to A.
    selected = {
        switch(words[i], 0, 1): int(dark[i]) for i in at_hub if words[i][2] == DOWN
    }
    assert len(selected) == 2 and overlap(selected, (3, 2, 1, 0)) == -1
    assert overlap(selected, (0, 2, 1, 3)) == 1  # swap just A and B
    assert overlap(selected, (3, 1, 2, 0)) == -1  # exchange the two neutrals only
    single = column(words, {k: 1 for k in selected})
    assert np.dot(single, single) == 2
    conditional = (
        sum(abs(kept[j]) ** 2 for j, i in enumerate(at_hub) if words[i][2] == DOWN)
        / survival
    )
    assert abs(conditional - 1 / 3) < 0.0001
    # Add one closed third around H-B-F-W-D-A-H. No divergence changes.
    # The hub currents into the originally symmetric A and B shift oppositely.
    changed_arms = (arms[0] - 1, arms[1] + 1, arms[2])
    _, broken = generator(STAR, start, changed_arms)
    assert np.array_equal((broken @ dark)[outside], np.zeros(len(outside)))
    assert any((broken @ broken @ dark)[outside])
    perturbed = probabilities(broken, dark, outside)
    assert perturbed[1]["joint_charge_probability"] > 1e-6
    # A detector that resolves all neutral origins replaces the ray with an
    # equal mixture of the six words. Symmetry makes their loss rates equal.
    tagged = probabilities(h, initial, outside)
    assert tagged[1]["joint_charge_probability"] > 0.01
    return {
        **monitor,
        "hub_held_initial_word": sharp,
        "stationary_energy": "19/2",
        "c4_control": dict(
            **c4,
            stationary_energy="37/4",
            electric_denominator=36,
            probe_count=MONITORS,
            postselection_infidelity_upper="1/50000000",
        ),
        "charge_retaining_kernel_rank": 1,
        "words_and_relative_amplitudes": [[words[i], int(dark[i])] for i in at_hub],
        "probe_count": MONITORS,
        "joint_survival_numeric": round(float(survival), 10),
        "joint_survival_exact_bounds": ["1/6", "(1 + 1/100000000)/6"],
        "postselection_infidelity_upper": "1/100000000",
        "ideal_leaf_B_negative_probability": "1/3",
        "conditional_bright_probability_upper": "1/30000000",
        "booked_route_comparison": {
            "two_origins_exchanged_using_only_charge_hops": -1,
            "transposing_just_charges_with_direct_occupied_occupied_swap": 1,
            "transposing_just_neutrals": -1,
            "dephased_neutrals": 0,
            "twice_around": 1,
        },
        "hub_wrong_charge_after_release": {
            "selected_eigenmode_exact": 0,
            "record_all_three_leaf_origins": tagged,
            "add_closed_third": perturbed,
        },
    }


def record_differences(chart):
    # The two interfering histories differ only by the location of one
    # charged leaf. Evolve their difference on the full camera. A neutral at
    # the hub can be reached from either charge arrangement by one contact.
    # The histories have the same terminal matter and the same entry
    # reference. Check the complete field at that terminal event.
    from .....openwave.row_07.exchange_routes import RING, SPUR

    hub = RING[1]
    leaves = (RING[0], RING[2], SPUR)
    output = []
    for u, v in combinations(leaves, 2):
        for updates in (0, 1):
            difference = ElectricField(chart.edges, faces=chart.faces)
            difference.apply_term(hub, u, swap_term(DOWN, UP))
            difference.apply_term(hub, v, swap_term(UP, DOWN))
            for _ in range(updates):
                difference.step()
            # A charge from the hub enters the opposite leaf, on each arm.
            for leaf, current in [(u, -3), (v, 3)]:
                term = (
                    swap_term(UP, DOWN, difference.read(hub, leaf))
                    if current == -3
                    else (swap_term(DOWN, UP, difference.read(hub, leaf)))
                )
                difference.apply_term(hub, leaf, term)
            seam, face = field_word(chart, difference)
            counts = [sum(x != 0 for x in values) for values in (seam, face)]
            assert bool(sum(counts)) == bool(updates)
            output.append(
                {
                    "leaves": [u, v],
                    "face_steps": updates,
                    "distinguishing_seams_faces": counts,
                }
            )
    return {
        "which_leaf_comparisons": output,
        "leading_hub_loss_coefficient_no_field_step": 0,
        "leading_hub_loss_coefficient_after_one_field_step": "1/2",
    }


def audit_native(native):
    chart = aperture()
    assert camera_records()["manifest_sha256"] == native["manifest_sha256"]
    enrolled = native["edges_rank_receipts_outward"]
    for a, b, rank, left, right, outward in enrolled + [native["closing_link"]]:
        row = (rank, left, right, outward) if a < b else (rank, right, left, -outward)
        assert chart.gateways[tuple(sorted((a, b)))] == row
    for a, b, _, left, right, outward in native["births"]:
        opening = [6 if w & 3 == 2 else 0 for w in (left, right)]
        terms = repair_terms(*opening)
        assert any(t.flux == outward for t in terms)
        assert len(terms) == 4
        for coin in (0, 1):
            weights = [t.amplitude for t in terms if t.collar[0] == coin]
            assert set(weights) == {sp.Rational(1, 2), sp.Rational(-1, 2)}
    assert native["signs_by_collar"] == [[1, -1, -1, 1]] * 16
    positions = native["core_H_A_B_C_D_E"]
    for key in ("H", "A"):
        paths = native["trajectories"]
        active = [tuple(row["loaded"]) for row in paths]
        for i, row in enumerate(paths):
            word = active[i]
            for a, b in native["route_" + key]:
                x, y = positions.index(a), positions.index(b)
                word = switch(word, x, y)
            assert word == tuple(row["hub_" + key + "_exchange"])
            assert (
                native["signs_by_collar"][0][active.index(word)]
                == -native["signs_by_collar"][0][i]
            )
    return record_differences(chart)


def experiment():
    data = (HERE / "native.json").read_bytes()
    native = json.loads(data)
    assert DOWN == 5 and UP == 4 and VACANT == 0 and KAPPA == 8
    field = audit_native(native)
    formation = [hub_herald(base) for base in (-2, -1)]
    opening = [
        r["negative_hub_readings"][0]["joint_charge_probability"] for r in formation
    ]
    release = {}
    for length, gain in product((4, 6), (8, 0)):
        release[f"sites_{length}_load_gain_{gain}"] = exposure_test(
            native, length, gain
        )
    assert [r["closed_at_all_exposures"] for r in release.values()] == [1, 6, 0, 0]
    return {
        "release": native["release"],
        "run": native["run"],
        "manifest_sha256": native["manifest_sha256"],
        "native_receipt_sha256": sha256(data).hexdigest(),
        "owners_H_A_B_C_D_E": native["core_H_A_B_C_D_E"],
        "both_neutral_pairs_and_donors_bright_router_probability": "1/64",
        "matched_open_contacts_hub_herald": formation,
        "both_neutral_pairs_and_donors_open_for_one_third": round(
            opening[0] * opening[1] / 4, 12
        ),
        "booked_charge_hop_class": history_checks(),
        "open_exchange_and_electric_contacts": release,
        "survival_by_charge_records": charge_monitor(native),
        "unparked_faces": field,
        "units": "Each active contact has (I-S)/2 plus eight per load mismatch, with E²/18 on its flux. Exposure is calibrated on the isolated exchange. Faces held except in the separate field comparison.",
        "scope": "Prepared replicas. All reported Born probabilities are computed from the instrument. A closed-hop sign and a stationary charge-conditioned mode do not identify intrinsic spin or unguided fermion motion.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    receipt = json.dumps(experiment(), indent=2) + "\n"
    if args.verify:
        assert receipt == (HERE / "readings.json").read_text()
        print(
            "Replayed the junction signs, release probabilities, survival bound and field controls."
        )
    else:
        print(receipt, end="")
