"""Read the cold optical carrier phase against vacuum at held route lengths and waits."""

import argparse
import gzip
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation.reference import operators
from .....row_29.emission_reception.measure import TOL, clock
from .....row_29.emitted_plane.measure import chord_in_receiver_frame
from .. import photon_routes_held as held
from .. import photon_routes_replay as replay
from ..closed_return.__main__ import enroll
from ..ranged_optical_steps.__main__ import OUT as RANGED
from ..ranged_optical_steps.__main__ import certify_positive_words, extended_paths
from ..retained_momentum_aperture.__main__ import reference_phase
from ..retained_optical_arrival.__main__ import apparatus
from ..vertex_or_transient.__main__ import verify


OUT = Path(__file__).with_name("receipt.json.gz")
SEEDS = (390353, 390359)
STARTS = 2**35
FAMILY = 16384
WAITS = (0, 1, 3, 7)
STOPS = (1, 2, 3, 4)
REFERENCE_SHOTS = 2**22


def scalar_carrier(path, modes, shifts, wait):
    """Vacuum stays fixed. Follow the single occupied lower line separately."""
    ground, hot = modes[:, (0, 1)].T
    first_turn = sum(operators(path[0][1], path[1][1], 0))
    np.testing.assert_allclose(first_turn, np.eye(6), atol=TOL, rtol=0)
    for left, right in ((ground, ground), (hot, ground)):
        pair = np.outer(left, right)
        booked = first_turn @ ((pair + pair.T)/2) @ first_turn.T
        np.testing.assert_allclose(booked, (pair + pair.T)/2, atol=TOL, rtol=0)

    gates = []
    for i in range(len(path)-1):
        same = np.eye(len(path))
        same[i:i+2, i:i+2] = .5
        gates.append(same)
    excited = np.eye(len(path))[:, 0]
    excited = gates[0] @ excited
    excited[0] = 0
    excited = gates[1] @ excited
    for count in range(1, shifts+1):
        excited = gates[count] @ gates[count+1] @ excited
        if count == shifts:
            booked = excited.copy()
            for _ in range(wait):
                excited = gates[count] @ excited
            np.testing.assert_array_equal(excited, booked)
        excited[count] = 0
    # The sharper right-port read also heralds the left port cold.
    right = excited[shifts+2]
    np.testing.assert_array_equal(right, 2.**(-shifts-2))
    return np.array([1., right])/sqrt(2)


def ramsey(receiver, prep, phase, rng):
    ground, hot = receiver
    hot *= phase
    norms = [abs(ground)**2, abs(hot)**2]
    accepts = sum(norms)
    rows = [[abs(ground + polarity*hot)**2/2, abs(ground - polarity*hot)**2/2, 1-accepts]
            for polarity in (1, -1j)]
    rows.append([*norms, 1-accepts])
    heralds = rng.binomial(STARTS, prep, size=(3, len(prep)))
    counts = np.array([rng.multinomial(n, p) for n, p in zip(heralds.sum(axis=1), rows, strict=True)])
    mean = (counts[:2, 0]-counts[:2, 1])/heralds[:2].sum(axis=1)
    radius = np.sqrt(2*log(2*FAMILY/.01)/heralds[:2].sum(axis=1))
    np.testing.assert_array_less(abs(mean - 2*ground*np.array([hot.real, hot.imag])), radius)
    angle = float(np.arctan2(mean[1], mean[0]))
    resolution = float(np.arcsin(np.linalg.norm(radius)/np.linalg.norm(mean)))
    assert abs(angle - np.angle(phase)) <= resolution
    return {
        "preparation_counts_by_reader_and_opening": heralds.tolist(),
        "X_Y_Z_counts_including_refusal": counts.tolist(),
        "raw_phase_quadratures": mean.tolist(), "phase": angle, "simultaneous_phase_radius_99": resolution,
    }


def polarization(receiver, modes, other_line, chord, prep, rng):
    # Measure the actual occupied receiver line on separate cohorts of the same cold event.
    ray = modes[:3, 1]
    hot_probability = float(abs(receiver[1])**2)
    settings = [ray, other_line, chord]
    exact = abs(np.stack(settings).conj() @ ray)**2
    exact = np.clip(exact, 0, 1)
    heralds = rng.binomial(STARTS, prep, size=(3, len(prep)))
    counts = np.array([
        rng.multinomial(n, [p*hot_probability, (1-p)*hot_probability, 1-hot_probability])
        for n, p in zip(heralds.sum(axis=1), exact, strict=True)
    ])
    hits = counts[:, 0]
    admitted = counts[:, :2].sum(axis=1)
    means = hits/admitted
    radius = np.sqrt(log(2*FAMILY/.01)/(2*admitted))
    np.testing.assert_array_less(abs(means-exact), radius)
    assert all(counts[:2, 1] == 0)
    assert means[2]-radius[2] > .24
    return {
        "analyzers": ("own_line", "other_route_line", "shared_gateway_chord"),
        "preparation_counts_by_reader_and_opening": heralds.tolist(),
        "hot_and_selected_hot_other_and_refusal": counts.tolist(),
        "conditional_probability": means.tolist(), "joint_99_radius": radius.tolist(),
        "exact_longitudinal_probability": float(exact[2]),
    }


def held_reference_clock(modes, turn, phase, rng):
    """Run a separate Ramsey reference through one turn per waiting offer."""
    ground, lower = modes[:, (0, 1)].T
    initial = (ground+lower)/sqrt(2)
    results = []
    for wait in WAITS:
        returned = np.linalg.matrix_power(turn, wait) @ initial
        probabilities = abs(np.array([initial, (ground+1j*lower)/sqrt(2)]).conj() @ returned)**2
        plus = rng.binomial(REFERENCE_SHOTS, np.clip(probabilities, 0, 1))
        measured = 2*plus/REFERENCE_SHOTS-1
        epsilon = sqrt(2*log(2*FAMILY/.01)/REFERENCE_SHOTS)
        expected = phase**wait
        np.testing.assert_array_less(abs(measured - [expected.real, expected.imag]), epsilon)
        signal = complex(*measured)
        radius = float(np.arcsin(sqrt(2)*epsilon/abs(signal)))
        assert abs(np.angle(signal / expected)) <= radius
        results.append({"turns": wait, "Ramsey_plus_counts": plus.tolist(),
                        "phase_modulo_two_pi": float(np.angle(signal)), "joint_99_phase_radius": radius})
    return results


def verify_extra_local_clock(modes, turn, phase):
    ground, lower = modes[:, (0, 1)].T
    vacuum = np.outer(ground, ground)
    ground_advance = np.vdot(ground, turn @ ground)**2
    np.testing.assert_allclose(turn @ vacuum @ turn.T, ground_advance * vacuum, atol=TOL, rtol=0)
    for pair in (np.outer(ground, lower), np.outer(lower, ground)):
        np.testing.assert_allclose(turn @ pair @ turn.T, phase*ground_advance*pair, atol=TOL, rtol=0)


def run():
    topology, source, *_ = enroll()
    raw = RANGED.read_bytes()
    old = json.loads(gzip.decompress(raw))
    design = json.loads(held.DESIGN.read_text())
    assert sha256(held.DESIGN.read_bytes()).hexdigest() == old["held_design_sha256"]
    starts = tuple(s-1 for s in design["held_parked_sweeps"])
    owners = topology["enrolled_owners"]
    paths = [path for _, path in extended_paths(topology)]
    instruments = [apparatus(path[:4]) for path in paths]
    starts_by_route = []

    def prepare(**record):
        if record["lag"] != 0:
            return
        row = []
        for path, (modes, _, _) in zip(paths, instruments, strict=True):
            stocks = np.array([record["native_material"][j, port] for j, port in path])
            ground, excited = modes[:3, (0, 1)].T
            herald = np.array([((ground+excited)/sqrt(2)).conj(), *([ground.conj()]*(len(path)-1))])
            row.append(float(np.clip(np.prod(abs(np.sum(stocks*herald, axis=1))**2), 0, 1)))
        starts_by_route.append(row)

    checked = replay.run(starts, record_booking=prepare, topology=topology, source=source)
    assert len(starts_by_route) == 16
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    reference_rng = [np.random.default_rng(seed+17) for seed in SEEDS]
    recorded = []
    for i, (path, (modes, levels, turns), prep) in enumerate(zip(paths, instruments, np.array(starts_by_route).T, strict=True)):
        labels = [[owners[j]["row"], p] for j, p in path]
        assert labels == old["routes"][i]["path"]
        certify_positive_words(path, modes)
        peer = next(j for j, candidate in enumerate(paths) if candidate[-1] == path[-1] and candidate[0][0] != path[0][0])
        other = instruments[peer][0][:3, 1]
        ray = modes[:3, 1]
        np.testing.assert_allclose(np.outer(ray, ray.conj()), np.outer(other, other.conj()), atol=TOL, rtol=0)
        m, n = (int(owners[path[k][0]]["address"]) for k in (4, 5))
        chord = chord_in_receiver_frame(m, n)[:3]
        phase = reference_phase(modes, levels, turns)
        verify_extra_local_clock(modes, turns[2][1], phase)
        terminal = scalar_carrier(path, modes, STOPS[-1], 0)
        stations = []
        for lab, clock_bank in zip(labs, reference_rng, strict=True):
            local_clock = clock(lab, modes, turns)
            assert all(side[0]["interval"][0] < levels[1] < side[0]["interval"][1] for side in local_clock)
            holds = []
            for stop in STOPS:
                each = [ramsey(scalar_carrier(path, modes, stop, wait), prep, 1, lab) for wait in WAITS]
                assert all(panel["simultaneous_phase_radius_99"] < .09 for panel in each)
                holds.append(each)
            controls = [ramsey(terminal, prep, active, lab) for active in (phase, phase.conjugate())]
            assert all(abs(p["phase"])-p["simultaneous_phase_radius_99"] > .79 for p in controls)
            stations.append({
                "source_and_receiver_reference_clocks": local_clock,
                "waiting_clock_ramsey_panel": held_reference_clock(modes, turns[2][1], phase, clock_bank),
                "passive_phase_by_stop_and_wait": holds,
                "extra_local_reference_turn_controls": controls,
                "same_pickup_polarization": polarization(terminal, modes, other, chord, prep, lab),
            })
        recorded.append({
            "ports": labels, "independent_chord_ranges": old["routes"][i]["ranges"],
            "preparation_by_opening": prep.tolist(), "stations": stations,
        })
    return {
        "cold_steps_receipt_sha256": sha256(raw).hexdigest(),
        "held_design_sha256": sha256(held.DESIGN.read_bytes()).hexdigest(),
        "archive_sign_bits_checked": checked["original_distinct_comparison_bits_checked"],
        "archive_terminal_bits_checked": checked["original_terminal_bits_checked"],
        "seeds": SEEDS, "starts_per_setting_and_held_opening": STARTS,
        "waiting_clock_reference_seed_offset": 17, "waiting_clock_shots_per_quadrature": REFERENCE_SHOTS,
        "cold_steps": STOPS, "extra_positive_offers": WAITS, "routes": recorded,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    data = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        OUT.write_bytes(gzip.compress(data, mtime=0))
    else:
        verify(json.loads(gzip.decompress(OUT.read_bytes())), json.loads(data))
    print("Vacuum-relative phase at held lengths and waits on", len(result["routes"]), "cold paths")
