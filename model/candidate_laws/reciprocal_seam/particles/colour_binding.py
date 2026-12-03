"""Measure prepared colour sectors of the vacancy-referenced reciprocal seam collider."""

import argparse
from itertools import combinations, permutations
import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh, expm_multiply

from ..openwave.row_01.collider_field import fixtures

OUT = Path(__file__).with_name("colour-binding.json")
SHOTS = 65536
KAPPA = 8


def sign(ordered):
    return (-1) ** sum(i > j for i, j in combinations(ordered, 2))


def chamber(f):
    # The birth station, its actual partner, and their booked shared gateway.
    edges = [(12 * i + a, 12 * i + b) for i in (0, 1) for a, b in f["local_edges"]]
    p = f["partner_index"]
    matches = [(a, b) for i, a, j, b in f["gateways"] if i == 0 and j == p]
    matches += [(b, a) for i, a, j, b in f["gateways"] if i == p and j == 0]
    assert matches == [(f["source_gateway"], f["partner_gateway"])]
    edges.append((matches[0][0], 12 + matches[0][1]))
    adj = [set() for _ in range(24)]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    assert len(edges) == 61 and set(map(len, adj)) == {5, 6}
    return adj, edges


def sector(adj, n, odd):
    sites = list(combinations(range(len(adj)), n))
    index = {s: i for i, s in enumerate(sites)}
    rows, cols, values = [], [], []
    for row, s in enumerate(sites):
        inside = sum(j in adj[i] for i, j in combinations(s, 2))
        boundary = sum(len(adj[i]) for i in s) - 2 * inside
        rows.append(row)
        cols.append(row)
        values.append((KAPPA + 0.5) * boundary + (inside if odd else 0))
        for k, i in enumerate(s):
            for j in sorted(adj[i].difference(s)):
                target = (*s[:k], j, *s[k + 1 :])
                rows.append(row)
                cols.append(index[tuple(sorted(target))])
                values.append(-0.5 * (sign(target) if odd else 1))
    h = coo_matrix((values, (rows, cols)), shape=(len(sites), len(sites))).tocsr()
    assert (h - h.T).nnz == 0
    e, v = eigsh(
        h,
        k=1,
        which="SA",
        tol=1e-12,
        v0=np.random.default_rng(981).normal(size=len(sites)),
    )
    assert np.linalg.norm(h @ v[:, 0] - e[0] * v[:, 0]) < 1e-8
    return h, index, round(float(e[0]), 8)


def moments_on_labelled_ports(edges, ports):
    # Independent check in a basis storing positions of red, green and blue.
    psi = {p: sign(p) / sqrt(6) for p in permutations(ports)}
    response = {}
    for p, amp in psi.items():
        for i, j in edges:
            q = tuple(j if x == i else i if x == j else x for x in p)
            delta_n = int(i in p) - int(j in p)
            response[p] = response.get(p, 0.0) + amp * (0.5 + KAPPA * delta_n**2)
            response[q] = response.get(q, 0.0) - amp * 0.5
    mean = sum(amp * response[p] for p, amp in psi.items())
    return mean, sum(amp * amp for amp in response.values()) - mean**2


def colour_meter():
    eye = np.eye(3)
    generators = []
    for i, j in combinations(range(3), 2):
        a = np.outer(eye[i], eye[j])
        generators.extend(((a + a.T) / 2, -0.5j * (a - a.T)))
    generators.extend((np.diag([1, -1, 0]) / 2, np.diag([1, 1, -2]) / (2 * sqrt(3))))
    eps = np.zeros((3, 3, 3))
    for p in permutations(range(3)):
        eps[p] = sign(p) / sqrt(6)
    anti = (np.outer(eye[0], eye[1]) - np.outer(eye[1], eye[0])) / sqrt(2)
    red = np.zeros_like(eps)
    red[0, 0, 0] = 1
    output = {}
    for name, vec in (
        ("one_colour", eye[0]),
        ("antisymmetric_colour_pair", anti),
        ("epsilon_colour_trimer", eps),
        ("three_red", red),
    ):
        readings = []
        for g in generators:
            total = sum(
                np.moveaxis(np.tensordot(g, vec, axes=(1, k)), 0, k)
                for k in range(vec.ndim)
            )
            readings.append(round(float(np.linalg.norm(total) ** 2), 10))
        output[name] = {
            "eight_squared_current_means": readings,
            "sum_C2": round(sum(readings), 8),
        }
    assert np.allclose([x["sum_C2"] for x in output.values()], [4 / 3, 4 / 3, 0, 6])
    return output


def project_separate_colours():
    """Prepare three distinct colours independently and assay their total colour."""
    names = list(permutations(range(3)))
    identity = np.eye(len(names))
    swaps = []
    for i, j in combinations(range(3), 2):
        swap = np.zeros_like(identity)
        for k, p in enumerate(names):
            w = list(p)
            w[i], w[j] = w[j], w[i]
            swap[names.index(tuple(w)), k] = 1
        swaps.append(swap)
    c2 = 3 * identity + sum(swaps)
    input_word = identity[0]
    output = {}
    for eigenvalue in (0, 3, 6):
        projection = identity
        for other in (0, 3, 6):
            if other != eigenvalue:
                projection = projection @ (c2 - other * identity) / (eigenvalue - other)
        word = projection @ input_word
        weight = float(word @ word)
        conditional = word / sqrt(weight)
        ports = [float(conditional @ ((identity - m) / 2) @ conditional) for m in swaps]
        assert np.allclose(c2 @ conditional, eigenvalue * conditional)
        assert np.isclose(76.5 + sum(ports), 79.5 - eigenvalue / 2)
        output[str(eigenvalue)] = {
            "probability": round(weight, 10),
            "three_internal_antisymmetric_probabilities": [round(x, 8) for x in ports],
            "conditional_energy_mean": 79.5 - eigenvalue / 2,
        }
    assert np.allclose(
        [v["probability"] for v in output.values()], [1 / 6, 2 / 3, 1 / 6]
    )
    return output


def gateway_reflections(adj, gateway):
    # Distance signatures to the gateway and its five home neighbours label the 12 ports.
    local = [set(js).intersection(range(12)) for js in adj[:12]]
    landmarks = [gateway, *sorted(local[gateway])]
    distances = np.full((12, 12), 99, dtype=int)
    for node in range(12):
        distances[node, node] = 0
        for j in local[node]:
            distances[node, j] = 1
    for k in range(12):
        distances = np.minimum(distances, distances[:, k, None] + distances[k, :])
    labels = {tuple(d): i for i, d in enumerate(distances[:, landmarks])}
    assert len(labels) == 12
    motions = []
    for rim in permutations(landmarks[1:]):
        reordered = [gateway, *rim]
        try:
            motion = [labels[tuple(d)] for d in distances[:, reordered]]
        except KeyError:
            continue
        if all({motion[j] for j in local[i]} == local[motion[i]] for i in range(12)):
            motions.append(motion)
    assert len(motions) == 10
    return motions, distances[gateway]


def release_singlet(adj, gateway, face, h, index, rng):
    motions, distance = gateway_reflections(adj, gateway)
    triangles = [
        s
        for s in combinations(range(12), 3)
        if all(j in adj[i] for i, j in combinations(s, 2))
    ]
    witnesses = []
    for s in triangles:
        g = next(
            m
            for m in motions
            if {m[i] for i in s} == set(s) and sign(tuple(m[i] for i in s)) == -1
        )
        assert g[gateway] == gateway and all(g[g[i]] == i for i in range(12))
        witnesses.append({"face": s, "home_reflection": g})
    assert len(witnesses) == 20
    any_at_receiver = np.array([index[s] for s in index if max(s) >= 12])
    all_at_receiver = np.array([index[s] for s in index if min(s) >= 12])
    initial = np.zeros(len(index))
    initial[index[face]] = 1
    # Fresh simultaneous receiver readout of its total stock number, after release.
    shots = 1 << 26
    flight = []
    for t in (1, 4, 8, 16):
        psi = expm_multiply((-1j * t) * h, initial)
        p_some = round(float(np.linalg.norm(psi[any_at_receiver]) ** 2), 12)
        assert np.linalg.norm(psi[all_at_receiver]) < 1e-10
        flight.append(
            {
                "exposure": t,
                "any_stock_probability": p_some,
                "any_stock_clicks": int(rng.binomial(shots, p_some)),
                "all_three_clicks": 0,
            }
        )
    # A nontriangular singlet is a control for the receiver's three-stock channel.
    ports = tuple(
        sorted(
            (gateway, int(distance.argmax()), min(adj[gateway].intersection(range(12))))
        )
    )
    column = np.zeros(len(index), dtype=np.int64)
    column[index[ports]] = 1
    modulus = 1000003
    doubled = (2 * h).astype(np.int64)
    for order in range(1, 41):
        column = (doubled @ column) % modulus
        nonzero = all_at_receiver[column[all_at_receiver] != 0]
        if len(nonzero):
            i = int(nonzero[0])
            comparator = {
                "source_ports": ports,
                "first_nonzero_power_of_2H": order,
                "receiver_ports": next(s for s, row in index.items() if row == i),
                "integer_matrix_element_modulo_1000003": int(column[i]),
            }
            break
    else:
        raise ValueError(
            "Control did not reach three receiving ports within forty powers"
        )
    return {
        "source_face": face,
        "twenty_exact_reflections": witnesses,
        "shots_per_release": shots,
        "receiver_reports": flight,
        "nontriangular_singlet_control": comparator,
    }


def experiment():
    rng = np.random.default_rng(2026120271)
    data = []
    for meta, f in fixtures():
        adj, edges = chamber(f)
        # Exclude every registered external mouth, including the ones held closed in this chamber.
        interior = sorted(set(range(12)).difference(f["cells"][0]["mouths"]))
        face = next(
            s
            for s in combinations(interior, 3)
            if all(j in adj[i] for i, j in combinations(s, 2))
        )
        separated = next(
            s
            for s in combinations(interior, 3)
            if all(j not in adj[i] for i, j in combinations(s, 2))
        )
        readings, spectra = {}, {}
        for name, spots, odd in (
            ("single", face[:1], True),
            ("colour_pair", face[:2], True),
            ("colour_singlet_triangle", face, True),
            ("three_red_triangle", face, False),
            ("colour_singlet_separated", separated, True),
        ):
            key = (len(spots), odd)
            if key not in spectra:
                spectra[key] = sector(adj, *key)
            h, index, ground = spectra[key]
            k = index[spots]
            expectation = float(h[k, k])
            variance = float(h.getrow(k).power(2).sum() - expectation**2)
            if name == "colour_singlet_triangle":
                assert np.allclose(
                    moments_on_labelled_ports(edges, spots), [expectation, variance]
                )
            edge_readings = []
            for i, j in edges:
                difference = int(i in spots) - int(j in spots)
                probability = (
                    0.5 if difference else int(i in spots and j in spots and odd)
                )
                edge_readings.append(
                    [i, j, difference**2, int(rng.binomial(SHOTS, probability))]
                )
            measured = sum(
                KAPPA * contrast + count / SHOTS
                for _, _, contrast, count in edge_readings
            )
            readings[name] = {
                "ports": spots,
                "expectation": expectation,
                "variance": variance,
                "measured_seam_sum": round(measured, 8),
                "lowest_chamber_line": ground,
                "edge_records": edge_readings,
            }
        assert readings["colour_singlet_triangle"]["expectation"] == 79.5
        assert readings["colour_singlet_triangle"]["variance"] == 2.25
        pair_threshold = (
            readings["single"]["lowest_chamber_line"]
            + readings["colour_pair"]["lowest_chamber_line"]
        )
        singlet_h, singlet_index, _ = spectra[(3, True)]
        release = release_singlet(
            adj, f["source_gateway"], face, singlet_h, singlet_index, rng
        )
        colour_outcomes = project_separate_colours()
        observed = rng.multinomial(SHOTS, [1 / 6, 2 / 3, 1 / 6])
        for (label, item), n in zip(colour_outcomes.items(), observed):
            item["C2_counts_from_separable_RGB"] = int(n)
            item["relative_entropy_to_unselected_C2_record_nats"] = round(
                float(-np.log(item["probability"])), 8
            )
            item["relative_entropy_using_measured_reference_nats"] = round(
                float(-np.log(n / SHOTS)), 8
            )

            p_odd = item["three_internal_antisymmetric_probabilities"]
            item["interior_counts_on_fresh_colour_tagged_copies"] = [
                int(rng.binomial(SHOTS, p)) for p in p_odd
            ]
            outer = rng.binomial(SHOTS, 0.5, 9)
            item["nine_boundary_antisymmetric_counts"] = outer.tolist()
            item["measured_conditional_energy"] = round(
                float(
                    9 * KAPPA
                    + (
                        sum(item["interior_counts_on_fresh_colour_tagged_copies"])
                        + outer.sum()
                    )
                    / SHOTS
                ),
                8,
            )
        data.append(
            {
                **meta,
                "separable_RGB_with_colour_meter": colour_outcomes,
                "released_triangle": release,
                "readings": readings,
                "independent_pair_plus_single_threshold_for_this_colour_channel": round(
                    pair_threshold, 8
                ),
            }
        )
    # The estimate adds at most 15 stochastic boundary-edge means in any arm.
    bound = sqrt(15 * np.log(2 * 8 * len(data) / 0.01) / (2 * SHOTS))
    return {
        "construction": "Fresh finite two-cell chambers at indexed births. External links held. Colour stocks and antisymmetric preparation are supplied. All other specified ports are vacant.",
        "shots_per_seam": SHOTS,
        "edge_record_columns": [
            "i",
            "j",
            "squared_load_difference",
            "antisymmetric_clicks",
        ],
        "finite_fixture_count": len(data),
        "simultaneous_99_percent_seam_sum_error": round(float(bound), 8),
        "calibrated_colour_meter": colour_meter(),
        "local_Q_per_colour": "1/3",
        "generic_2_plus_1_floor": 104,
        "three_separate_singles_floor": 120,
        "singlet_triangle_weight_below_104_lower_bound": round(
            1 - 2.25 / (2.25 + (104 - 79.5) ** 2), 9
        ),
        "fixtures": data,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = experiment()
    packed = json.dumps(result, separators=(",", ":"), allow_nan=False)
    if args.verify:
        if json.loads(packed) != json.loads(OUT.read_bytes()):
            raise ValueError("Colour-sector records changed")
        print(
            "Verified six two-cell chambers, seam readings, colour currents and spectral thresholds."
        )
    else:
        print(packed)
