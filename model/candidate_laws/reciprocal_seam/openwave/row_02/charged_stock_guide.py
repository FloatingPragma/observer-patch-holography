"""Compare the same heralded weak single on two independently booked Level 13 rings."""

import argparse
from hashlib import sha256
import json
from math import atan2, cos, pi, sin, sqrt
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm
from scipy.stats import beta

from ..row_30.cross_level import RUNS, level13_rows
from ...thermal_probes.work.work_probe import observed
from .compact_lepton_tag import HERE, SHOTS, SOURCE

RESULT = HERE / "charged-stock-guide.json"


def find_guide(measurement, history):
    """Select solely by archived station enrollment and the fixture's port chart."""
    birth, f = measurement["birth"], measurement["fixture"]
    port_graph = nx.Graph()
    port_graph.add_edges_from(f["local_edges"])
    station_graph = nx.Graph()
    chart, contacts = {}, {}
    for i, a, j, b in f["gateways"]:
        u, v = (f["cells"][idx]["offset"] for idx in (i, j))
        at_u = [event for event in history(u)[2] if event[1] == v]
        if at_u:
            opposite = next(event for event in history(v)[2] if event[1] == u)
            rank, _, q, p, decision = at_u[0]
            assert opposite == (rank, u, p, q, decision)
            chart[u, v], chart[v, u] = a, b
            contacts[u, v], contacts[v, u] = (
                [rank, q, p, decision],
                [rank, p, q, decision],
            )
            station_graph.add_edge(u, v)
    v, u = birth["partner_offset"], birth["source_offset"]
    assert contacts[u, v] == [birth["formation_rank"], 2, 0, 1]
    station_graph.remove_edge(u, v)
    stations = min(nx.all_shortest_paths(station_graph, v, u))
    path, booked = [], []
    for j, station in enumerate(stations):
        prev, nxt = stations[j - 1], stations[(j + 1) % len(stations)]
        ports = min(
            nx.all_shortest_paths(port_graph, chart[station, prev], chart[station, nxt])
        )
        path.extend([station, port] for port in ports)
        booked.append(
            [
                station,
                chart[station, nxt],
                nxt,
                chart[nxt, station],
                *contacts[station, nxt],
            ]
        )
    assert len({tuple(p) for p in path}) == len(path)
    # In the guide with all other links held, the donor can park the
    # heralded neutral partner at a vacant internal port outside the guide.
    on_donor = {port for station, port in path if station == u}
    possible = set(port_graph[chart[u, v]]) - on_donor
    park = min(possible)
    return path, booked, [u, chart[u, v], park]


def quadratures(amplitude, rng):
    counts = [
        int(rng.binomial(SHOTS, np.clip((1 + value) / 2, 0, 1)))
        for value in (amplitude.real, amplitude.imag)
    ]
    x, y = [2 * count / SHOTS - 1 for count in counts]
    return counts, atan2(y, x)


def spectral_panel(path, rng):
    length = len(path)
    shift = np.roll(np.eye(length), 1, axis=0)
    # Build the one-occupied-port restriction by summing each edge projector and contrast.
    h = np.zeros((length, length))
    projectors = []
    for a in range(length):
        b = (a + 1) % length
        x = np.zeros(length)
        x[a], x[b] = 1 / sqrt(2), -1 / sqrt(2)
        projector = np.outer(x, x)
        projectors.append(projector)
        h += projector
        h[a, a] += 8
        h[b, b] += 8
    transfer = expm(-1j * h / 8)
    fitted = []
    # Across both guides at most 2L such intervals are queried. Equal moduli
    # give identical Bernoulli parameter at every edge for a given mode.
    tail = 0.01 / (4 * length)
    for j in range(-(length // 2) + 1, length // 2 + 1):
        k = 2 * pi * j / length
        # Project the receiving mouth onto translation eigenvalue exp(+ik).
        ray = np.exp(-1j * k * np.arange(length)) / sqrt(length)
        assert np.allclose(shift @ ray, np.exp(1j * k) * ray)
        energy = float(np.vdot(ray, h @ ray).real)
        residual = np.linalg.norm(h @ ray - energy * ray)
        assert residual < 1e-10 and abs(energy - 16 - 1 + cos(k)) < 1e-10
        trans_counts, k_read = quadratures(np.vdot(ray, shift @ ray), rng)
        phase_counts, angle = quadratures(np.vdot(ray, transfer @ ray), rng)
        edge_counts = [
            int(rng.binomial(SHOTS, np.clip(np.vdot(ray, proj @ ray).real, 0, 1)))
            for proj in projectors
        ]
        assert all(abs(ray[i]) > 0 for i in range(length))
        # In every full load measurement exactly two ends of links change from
        # occupied to vacant. All other contrasts vanish in every accepted replica.
        e_read = 16 + sum(edge_counts) / SHOTS
        clicks = sum(edge_counts)
        trials = SHOTS * length
        lo = beta.ppf(tail, clicks, trials - clicks + 1) if clicks else 0
        hi = beta.ppf(1 - tail, clicks + 1, trials - clicks) if clicks < trials else 1
        fitted.append(
            {
                "j": j,
                "k": round(k, 10),
                "registered_energy": round(energy, 10),
                "measured_energy_from_edge_counts": round(e_read, 9),
                "pooled_edge_energy_99_joint": [
                    16 + float(lo) * length,
                    16 + float(hi) * length,
                ],
                "registered_group_velocity": round(sin(k), 10),
                "translation_bright_xy": trans_counts,
                "translation_angle_read": round(k_read, 9),
                "exchange_projector_brights_per_edge": edge_counts,
                "controlled_exposure_bright_xy": phase_counts,
                "phase_frequency_read": round(-angle * 8, 9),
            }
        )
    lookup = {r["j"]: r for r in fitted}
    rest = lookup[0]["registered_energy"]
    c2 = (lookup[1]["registered_energy"] ** 2 - rest**2) / lookup[1]["k"] ** 2
    measured_c2 = (
        lookup[1]["measured_energy_from_edge_counts"] ** 2 - rest**2
    ) / lookup[1]["k"] ** 2
    c2_range = [
        (val**2 - rest**2) / lookup[1]["k"] ** 2
        for val in lookup[1]["pooled_edge_energy_99_joint"]
    ]
    mass_shell = []
    for j in range(2, length // 2 + 1):
        r = lookup[j]
        flat = sqrt(rest**2 + c2 * r["k"] ** 2)
        actual = r["registered_energy"]
        prediction = [sqrt(rest**2 + slope * r["k"] ** 2) for slope in c2_range]
        interval = r["pooled_edge_energy_99_joint"]
        excluded = prediction[0] > interval[1] or interval[0] > prediction[1]
        mass_shell.append(
            {
                "j": j,
                "measured_minus_measured_first_mode_mass_shell": round(
                    r["measured_energy_from_edge_counts"]
                    - sqrt(rest**2 + measured_c2 * r["k"] ** 2),
                    8,
                ),
                "fit_first_mode_only_predicted_energy_99_joint": [
                    round(x, 8) for x in prediction
                ],
                "incompatible_at_joint_99": excluded,
                "exact_minus_first_mode_mass_shell": round(actual - flat, 8),
            }
        )
    assert mass_shell[-1]["incompatible_at_joint_99"]
    return {
        "ring_ports": length,
        "target_sector_acceptance_given_lower": f"1/{length}",
        "shots_per_binary_comparison": SHOTS,
        "contrast_count_per_complete_measurement": 2,
        "frequency_exposure": "1/8",
        "rest_current": 0,
        "registered_mode_1_c_squared": round(c2, 9),
        "measured_mode_1_c_squared": round(measured_c2, 9),
        "measured_mode_1_c_squared_joint_99_bounds": [round(x, 9) for x in c2_range],
        "momentum_panels": fitted,
        "held_out_graph_momentum_mass_shell": mass_shell,
        "measured_by_edge_panels": "Shots per edge projector on separate replicas, two observed unequal-load bonds per accepted all-guide occupancy receipt; X and Y for the cyclic translation and a controlled 1/8 chamber exposure.",
    }


def run(cache):
    reader, used = level13_rows(
        cache, cache / "manifest.json", RUNS.parent.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json"
    )
    history = observed(reader)
    source = SOURCE.read_bytes()
    rng = np.random.default_rng(202612020211)
    results = []
    for measurement in json.loads(source)["measurements"]:
        path, bookings, parked = find_guide(measurement, history)
        f = measurement["fixture"]
        tagged_port = f["partner_internal_port"]
        release_probability = f["partner_compact_mode"][tagged_port] ** 2
        assert abs(release_probability - 1 / 3) < 1e-10
        assert [measurement["birth"]["partner_offset"], f["partner_gateway"]] == path[0]
        assert list(sorted((f["partner_gateway"], tagged_port))) in [
            sorted(edge) for edge in f["local_edges"]
        ]
        accepted = int(rng.binomial(SHOTS, release_probability))
        results.append(
            {
                "birth": measurement["birth"],
                "alternative_release_from_the_charged_compact_tag": {
                    "tagged_inward_port": tagged_port,
                    "mouth": f["partner_gateway"],
                    "issued": SHOTS,
                    "accepted_address_tags_for_swap_back_to_mouth": accepted,
                    "address_probability": "1/3",
                },
                "contact_receipts_station_port_station_port_rank_q_p_decision": bookings,
                "guide_coordinates": path,
                "held_neutral_park_station_from_to": parked,
                "observations": spectral_panel(path, rng),
            }
        )
    return {
        "fixture_sha256": sha256(source).hexdigest(),
        "input_shards_sha256": used,
        "two_booked_guides": results,
        "scope": "Source is replayed on the two registered births. A remote weak-upper herald, parked off guide, prepares the weak-lower stock on the receiving mouth. The independently supplied collider turn holds off-guide links, projects translation sectors, and supplies the clock exposure. The archived records supply the bookings, not the frequency measurements.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("level13_cache", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.level13_cache)
    if args.verify:
        if result != json.loads(RESULT.read_bytes()):
            raise ValueError("Booked charged-stock guide differs from its receipt")
        print(
            "Verified two booked guides, all momenta, energy and relative-phase panels."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
