"""Compare the polarization of cold arrivals at one gap on a shared gateway."""

import argparse
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from .....row_29.emission_reception.measure import TOL, act, branch, clock
from .....row_29.emitted_plane.measure import chord_in_receiver_frame
from .. import photon_routes_held as held
from .. import photon_routes_replay as replay
from ..closed_return.__main__ import enroll
from ..retained_optical_arrival.__main__ import OUT as ARRIVAL
from ..retained_optical_arrival.__main__ import apparatus, candidate_routes
from ..vertex_or_transient.__main__ import verify


OUT = Path(__file__).with_name("receipt.json")
SEEDS = (390241, 390247)
STARTS = 2**31
SETTINGS = 4096
PAIRS = list(combinations(range(3), 2))
WORDS = tuple(product((0, 1), repeat=3))


def accepted(modes, line, turns):
    ground, source = modes[:, (0, line)].T
    cold = np.outer(ground, ground.conj())
    positive = modes[:, 1:] @ modes[:, 1:].conj().T
    incoming = np.einsum("a,b,c,d->abcd", source, ground, ground, ground)
    arrivals = []
    for word in WORDS:
        material = incoming
        for site, (turn, sign) in enumerate(zip(turns, word, strict=True)):
            material = branch(material, site, sign, turn[sign])
            if site == 0:
                material = act(act(material, cold, 0), positive, 1)
        relay_cold = np.einsum("abcd,a,b,c->d", material, *([ground.conj()] * 3))
        arrivals.append(positive @ relay_cold)
    arrivals = np.array(arrivals)
    np.testing.assert_allclose(np.sum(abs(arrivals)**2, axis=1), 1/64, atol=TOL, rtol=0)
    np.testing.assert_allclose(abs(arrivals @ source.conj())**2, 1/64, atol=TOL, rtol=0)
    np.testing.assert_allclose(arrivals[:, 3:], 0, atol=TOL, rtol=0)
    return arrivals[:, :3]


def directions(chord):
    axes = np.eye(3)
    a = np.cross(chord, axes[np.argmin(abs(chord))])
    a /= np.linalg.norm(a)
    return np.column_stack((a, np.cross(chord, a)))


def analyze(arrivals, chord, prepared, rng):
    axes = np.eye(3)
    settings = np.vstack((
        axes,
        [(axes[i] + axes[j])/sqrt(2) for i, j in PAIRS],
        [(axes[i] + 1j*axes[j])/sqrt(2) for i, j in PAIRS],
        chord,
    ))
    bright = abs(settings.conj() @ arrivals.T)**2
    np.testing.assert_allclose(bright, np.repeat(bright[:, :1], len(WORDS), axis=1), atol=TOL, rtol=0)
    bright = np.clip(bright, 0, 1/64)
    categories = np.c_[bright, 1/64-bright, np.full(len(settings), 7/8)]
    heralds = rng.binomial(STARTS, prepared, size=(len(settings), len(prepared)))
    counts = np.array([rng.multinomial(n, p) for n, p in zip(heralds.sum(axis=1), categories, strict=True)])
    hits = counts[:, :8].sum(axis=1)
    denoms = hits + counts[:, 8:16].sum(axis=1)
    probabilities = hits / denoms
    errors = np.sqrt(log(2 * SETTINGS / .01) / (2 * denoms))
    assert np.all(abs(probabilities - 64*bright[:, 0]) <= errors)
    diagonal = probabilities[:3]
    rho = np.diag(diagonal).astype(complex)
    for n, (i, j) in enumerate(PAIRS):
        base = (diagonal[i] + diagonal[j])/2
        rho[i, j] = probabilities[3+n] - base + 1j * (base - probabilities[6+n])
        rho[j, i] = rho[i, j].conj()
    bound = (1 + 4*sqrt(2)) * float(errors[:9].max())
    panel = {
        "preparation_heralds_by_opening_and_setting": heralds.tolist(),
        "bright_then_dark_by_word_and_all_other": counts.tolist(),
        "rho_real": rho.real.tolist(), "rho_imag": rho.imag.tolist(), "rho_operator_radius_99": bound,
        "longitudinal_probability_and_radius_99": [float(probabilities[-1]), float(errors[-1])],
    }
    return panel, rho


def two_route_bounds(panels, chord):
    data, densities = zip(*panels, strict=True)
    total = sum(densities)
    tangent = directions(chord)
    errors = sum(panel["rho_operator_radius_99"] for panel in data)
    long_bounds = [p - r for p, r in (panel["longitudinal_probability_and_radius_99"] for panel in data)]
    return {
        "shared_polarization_second_eigenvalue_lower_99": float(np.linalg.eigvalsh(total)[-2] - errors),
        "projected_second_eigenvalue_lower_99": float(np.linalg.eigvalsh(tangent.T @ total @ tangent)[0] - errors),
        "all_real_directions_longitudinal_sum_lower_99": float(np.linalg.eigvalsh(total.real)[0] - errors),
        "chord_longitudinal_sum_lower_99": sum(long_bounds),
    }


def run():
    topology, source, *_ = enroll()
    raw = ARRIVAL.read_bytes()
    prior = json.loads(gzip.decompress(raw))
    design = json.loads(held.DESIGN.read_text())
    assert sha256(held.DESIGN.read_bytes()).hexdigest() == prior["held_design_sha256"]
    starts = tuple(s-1 for s in design["held_parked_sweeps"])
    routes = candidate_routes(topology)
    owners = topology["enrolled_owners"]
    groups = {}
    instruments = []
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    for i, (link, sites) in enumerate(routes):
        groups.setdefault(link, []).append(i)
        addresses = [[owners[j]["row"], port] for j, port in sites]
        clock_data = prior["acquisition_settings"]["routes"][i]
        assert addresses == clock_data["sites"]
        modes, gaps, turns = apparatus(sites)
        np.testing.assert_allclose(gaps[1:], clock_data["clear_clock_gaps"], atol=TOL, rtol=0)
        instruments.append((modes, gaps, [accepted(modes, line, turns) for line in (1, 2)]))
    assert sorted(map(len, groups.values())) == [1, 1, 2, 2]
    preparations = []

    def book(**record):
        if record["lag"] != 0:
            return
        saved = prior["held_bookings"][len(preparations)]
        assert record["start"] == saved["record_sweep"]
        rows = []
        for i, (link, sites) in enumerate(routes):
            assert record["native"][link] == saved["routes"][i]["ordinary_gateway_byte"]
            modes, _, _ = instruments[i]
            archived = np.array([record["native_material"][j, port] for j, port in sites])
            ground_probs = abs(archived[1:] @ modes[:3, 0].conj())**2
            launch_probs = abs(modes[:3, 1:].conj().T @ archived[0])**2
            rows.append(np.clip(launch_probs * ground_probs.prod(), 0, 1).tolist())
        preparations.append(rows)

    checked = replay.run(starts, record_booking=book, topology=topology, source=source)
    assert len(preparations) == 16
    preparations = np.array(preparations)
    panes = []
    minimum_upper = []
    minimum_native_rank = []
    minimum_projected_rank = []
    for link, members in groups.items():
        a, b, _, _, p, q, _ = topology["enrolled_links"][link]
        chord = chord_in_receiver_frame(int(owners[a]["address"]), int(owners[b]["address"]))[:3]
        native = []
        for lab in rngs:
            rows = []
            for i in members:
                _, _, arrivals = instruments[i]
                rows.append([analyze(ray, chord, preparations[:, i, j], lab)
                             for j, ray in enumerate(arrivals)])
            rows_by_line = list(zip(*rows, strict=True))
            bounds = [two_route_bounds(panel, chord) for panel in rows_by_line] if len(members) == 2 else []
            if bounds:
                minimum_upper.append(bounds[1]["all_real_directions_longitudinal_sum_lower_99"])
                minimum_native_rank.extend(p["shared_polarization_second_eigenvalue_lower_99"] for p in bounds)
                minimum_projected_rank.extend(p["projected_second_eigenvalue_lower_99"] for p in bounds)
            native.append({"terminal_analyzers_by_route_and_line": [[pair[0] for pair in row] for row in rows],
                           "paired_support_bounds_by_line": bounds})

        cross_alignment = None
        control = []
        if len(members) == 2:
            left, right = (instruments[i][0][:3, 1] for i in members)
            np.testing.assert_allclose([left.imag, right.imag], 0, atol=TOL, rtol=0)
            axis = np.cross(left.real, right.real)
            cross_alignment = float(abs(chord @ axis) / np.linalg.norm(axis))
            gap = instruments[members[0]][1][1]
            control_modes = np.pad(np.column_stack((chord, directions(chord))), ((0, 3), (0, 0)))
            hot = control_modes[:, 1:] @ control_modes[:, 1:].T
            idle = np.eye(6)
            pulse = idle + (np.exp(-1j*gap) - 1) * hot
            controls = [[idle, pulse], [idle, idle], [idle, pulse.conj().T]]
            test = [accepted(control_modes, line, controls) for line in (1, 2)]
            for lab in rngs:
                clocks = clock(lab, control_modes, controls)
                assert all(row["interval"][0] < gap < row["interval"][1] for side in clocks for row in side)
                panel = [analyze(ray, chord, np.ones(1), lab) for ray in test]
                summary = two_route_bounds(panel, chord)
                assert summary["projected_second_eigenvalue_lower_99"] > .99
                assert all(row[0]["longitudinal_probability_and_radius_99"][0] == 0 for row in panel)
                control.append({"same_gap_clocks": clocks, "two_launch_panels": [pair[0] for pair in panel],
                                "support_bounds": summary})
        panes.append({
            "gateway_source_receiver": [[owners[a]["row"], p], [owners[b]["row"], q]],
            "chord_in_common_receiving_chart": chord.tolist(),
            "route_indices_in_arrival_receipt": members,
            "native_clock_gaps_by_route": [instruments[i][1][1:].tolist() for i in members],
            "native": native,
            "lower_line_common_normal_absolute_chord_alignment": cross_alignment,
            "supplied_transverse_pair": control,
        })
    assert min(minimum_upper) > .16
    assert min(minimum_native_rank) > 0 and min(minimum_projected_rank) > 0
    return {
        "retained_arrival_receipt_sha256": sha256(raw).hexdigest(),
        "held_design_sha256": sha256(held.DESIGN.read_bytes()).hexdigest(),
        "original_sign_bits_checked": checked["original_distinct_comparison_bits_checked"],
        "original_terminal_bits_checked": checked["original_terminal_bits_checked"],
        "seeds": list(SEEDS), "starts_per_opening_and_setting": STARTS,
        "openings": [start+1 for start in starts], "four_herald_probabilities": preparations.tolist(),
        "native_clock_gaps_99": prior["clock_interval_union_by_line"], "shared_gateways": panes,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = run()
    if args.write:
        OUT.write_text(json.dumps(receipt, separators=(",", ":"), allow_nan=False) + "\n")
    else:
        verify(json.loads(OUT.read_text()), receipt)
    for row in receipt["shared_gateways"]:
        print(row["gateway_source_receiver"], [lab["paired_support_bounds_by_line"] for lab in row["native"]])
