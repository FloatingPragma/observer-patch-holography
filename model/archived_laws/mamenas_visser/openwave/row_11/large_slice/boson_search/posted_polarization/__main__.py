"""Compare posted optical appointments with the readout of a retained reference."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from .. import photon_routes_held as held
from .. import photon_routes_replay as replay
from ..two_hop_work.__main__ import clear_path


HERE = Path(__file__).resolve().parent
DESIGN = HERE / "design.json"
RECEIPT = HERE / "receipt.json"
AXES = (
    np.array([[0, 1], [1, 0]]),
    np.array([[0, -1j], [1j, 0]]),
    np.diag([1, -1]),
)
TOL = 2e-12


def ordinary_appointments(design):
    """Bind both local-factor circuits to their actual enrolled observer words."""
    topology = json.loads(replay.CENSUS.read_bytes())
    owners = topology["enrolled_owners"]
    links = topology["enrolled_links"]
    donor, relay, *receivers = (
        next(i for i, owner in enumerate(owners) if owner["row"] == row)
        for row in design["source_and_bridge_rows"] + design["receiver_rows"]
    )
    live, = (i for i, link in enumerate(links) if set(link[:2]) == {donor, relay})
    first = links[live]
    assert first[:2] == [donor, relay] and first[-1]
    donor_port, relay_in = first[4:6]
    assert not owners[donor]["sector_word"] & (1 << donor_port)
    routes = []
    for receiver in receivers:
        exit_index, = (i for i, e in enumerate(links) if set(e[:2]) == {relay, receiver})
        a, _, _, _, p, q, active = links[exit_index]
        assert not active
        relay_out, receiver_port = (p, q) if a == relay else (q, p)
        assert not owners[receiver]["sector_word"] & (1 << receiver_port)
        path = clear_path(owners[relay]["sector_word"], relay_in, relay_out)
        routes.append((receiver, receiver_port, exit_index, path))
    inside_gate = replay.rotation_bank(*first[4:6])[:, 0]
    np.testing.assert_allclose(
        inside_gate.transpose(0, 2, 1) @ inside_gate,
        np.broadcast_to(np.eye(3), inside_gate.shape), atol=TOL, rtol=0,
    )
    trace = {i: Counter() for i in receivers}
    changed = Counter()

    def observe(**record):
        for receiver, receiver_port, exit_index, _ in routes:
            actual, altered = record["native"], record["parked"]
            changed[receiver] += int(actual[exit_index] != altered[exit_index])
            for arm in (actual, altered):
                trace[receiver][(int(arm[live]).bit_count(), int(arm[exit_index]).bit_count())] += 1
            # The shared comparator reports a word, even on the exterior
            # identity turn. Stored material on its two sides stays separate.
            np.testing.assert_array_equal(
                record["native_material"][receiver, receiver_port],
                record["parked_material"][receiver, receiver_port],
            )

    held_design = json.loads(held.DESIGN.read_bytes())
    starts = tuple(s - 1 for s in held_design["held_parked_sweeps"])
    observed = replay.run(starts, record_booking=observe)
    panels = []
    for receiver, receiver_port, exit_index, path in routes:
        exit_gate = replay.rotation_bank(*links[exit_index][4:6])[:, 0]
        np.testing.assert_allclose(
            exit_gate, np.broadcast_to(np.eye(3), exit_gate.shape), atol=TOL, rtol=0,
        )
        # Test the complete posted menu on local reference preparations.
        # Each local output has its own complete set of three basis reads.
        for first_count, second_count in product(range(9), repeat=2):
            relay_read = abs(inside_gate[first_count])**2
            receiver_read = abs(exit_gate[second_count])**2
            np.testing.assert_allclose(relay_read.sum(axis=0), 1., atol=TOL, rtol=0)
            np.testing.assert_array_equal(receiver_read, np.eye(3))
        assert sum(trace[receiver].values()) == 2 * len(starts) * replay.LAGS
        panels.append({
            "address_row": owners[receiver]["row"],
            "port": receiver_port,
            "local_relay_path": list(path),
            "paired_exterior_words_changed": changed[receiver],
            "paired_exterior_material_changed": 0,
            "possible_first_and_second_posted_count_pairs": 81,
            "observed_count_pair_histogram_both_arms": [
                [*pair, count] for pair, count in sorted(trace[receiver].items())
            ],
        })
    return {
        "archive_sha256": sha256(replay.SOURCE.read_bytes()).hexdigest(),
        "route_census_sha256": sha256(replay.CENSUS.read_bytes()).hexdigest(),
        "held_route_design_sha256": sha256(held.DESIGN.read_bytes()).hexdigest(),
        "archived_sign_bits_verified": observed["original_distinct_comparison_bits_checked"],
        "archived_terminal_bits_verified": observed["original_terminal_bits_checked"],
        "held_appointments_per_receiver": len(starts) * replay.LAGS,
        "receivers": panels,
    }


def retained_panel(relay_ports, control):
    """Joint probabilities for loss, gain and a transported polarization report."""
    # Axes 1 through relay_ports+2 describe source, relay and receiver
    # materials. The qutrit energy alphabet is [0, 1, 1] by preparation.
    far = relay_ports + 2
    shape = (2,) + (3,) * far
    source = np.zeros(shape)
    for axis in (0, 1):
        source[(axis, 0 if control == "blank" else axis + 1) + (0,) * (far - 1)] = 1/sqrt(2)
    energy = (np.indices(shape)[1:] != 0).sum(axis=0)
    expected_energy = 0 if control == "blank" else 1
    assert not np.any(source[energy != expected_energy])
    for a in range(1, far):
        assert np.array_equal(energy, energy.swapaxes(a, a + 1))

    admitted = np.zeros((4, 4))
    weights = []
    for a, b in product((1, -1), repeat=2):
        after_first = (source + a * source.swapaxes(1, 2))/2
        for port in range(2, far - 1):
            after_first = after_first.swapaxes(port, port + 1)
        if control == "phase_erased":
            packets = [
                np.where(np.indices(shape)[far - 1] == level, after_first, 0)
                for level in range(3)
            ]
        else:
            packets = [after_first]
        branch_probability, transferred = 0., 0.
        for wave in packets:
            if control == "blocked":
                after_second = wave if b == 1 else np.zeros_like(wave)
            else:
                after_second = (wave + b*wave.swapaxes(far - 1, far))/2
            assert not np.any(after_second[energy != expected_energy])
            polarized = after_second[(slice(None),) + (0,)*(far - 1) + (slice(1, 3),)]
            v = polarized.flatten()
            admitted += np.outer(v, v)
            transferred += float(v @ v)
            branch_probability += float((after_second**2).sum())
        weights.append([branch_probability, transferred])
    np.testing.assert_allclose(sum(v[0] for v in weights), 1, atol=TOL, rtol=0)
    np.testing.assert_allclose(admitted.trace(), sum(v[1] for v in weights), atol=TOL, rtol=0)
    return admitted, np.round(weights, 12).tolist()


def paired_law(accepted, axis):
    """Count both signs and the common refusal in original-start units."""
    admission = accepted.trace().real
    identity = np.eye(2)
    signs = product((1, -1), repeat=2)
    raw = [np.trace(np.kron((identity + a*axis)/2, (identity + b*axis)/2) @ accepted).real
           for a, b in signs]
    probs = np.clip([*raw, 1 - admission], 0., 1.)
    return probs / probs.sum()


def run():
    design = json.loads(DESIGN.read_bytes())
    ordinary = ordinary_appointments(design)
    shots = design["shots_per_panel"]
    stations = [np.random.default_rng(seed) for seed in design["station_seeds"]]
    controls = ("retained", "phase_erased", "blocked", "blank", "classical_copy")
    comparisons = 4 * len(stations) * len(controls) * len(ordinary["receivers"])
    mean_error = sqrt(2 * log(2*comparisons / design["simultaneous_error_rate"]) / shots)
    rows = []
    for route in ordinary["receivers"]:
        result = {}
        for control in controls:
            if control == "classical_copy":
                # Source reads its Z tag and posts it. A separately powered
                # receiver prepares the same tag in its one-rung pair. Two
                # common acceptance bits copy the supplied retained rate.
                accepted = np.diag([1/8, 0, 0, 1/8])
                branches = None
            else:
                accepted, branches = retained_panel(len(route["local_relay_path"]), control)
            probabilities = np.stack([paired_law(accepted, axis) for axis in AXES])
            score = probabilities[:, :4] @ np.array([1, -1, -1, 1])
            p = float(accepted.trace())
            expected_p, expected_score = {
                "retained": (.25, .75),
                "phase_erased": (.25, .25),
                "classical_copy": (.25, .25),
                "blocked": (0., 0.),
                "blank": (0., 0.),
            }[control]
            np.testing.assert_allclose([p, score @ [1, -1, 1]], [expected_p, expected_score],
                                       atol=TOL, rtol=0)
            counts = [np.stack([station.multinomial(shots, prob) for prob in probabilities])
                      for station in stations]
            paired = [bank[:, :4] @ np.array([1, -1, -1, 1]) / shots for bank in counts]
            lower_margins = [
                signed @ [1, -1, 1] - (1 - bank[0, -1]/shots) - 3.5*mean_error
                for signed, bank in zip(paired, counts, strict=True)
            ]
            assert all((margin > 0) == (control == "retained") for margin in lower_margins)
            result[control] = {
                "raw_joint_admission": round(p, 12),
                "raw_xx_yy_zz": np.round(score, 12).tolist(),
                "probability_by_sign_word_total_and_admitted": branches,
                "receiver_local_supply_debit_on_admission": int(control == "classical_copy"),
                "per_station_counts_by_axis": [bank.tolist() for bank in counts],
                "lower_bound_score_minus_admission": np.round(lower_margins, 9).tolist(),
            }
        rows.append({"receiver_row": route["address_row"], "controls": result})
    return {
        "design_sha256": sha256(DESIGN.read_bytes()).hexdigest(),
        "ordinary_appointments": ordinary,
        "axes": ["XX", "YY", "ZZ"],
        "count_columns": ["++", "+-", "-+", "--", "refused"],
        "retained_sign_words": ["++", "+-", "-+", "--"],
        "shots_per_panel_and_station": shots,
        "simultaneous_signed_mean_margin_99": round(mean_error, 9),
        "independent_receiver_controls": rows,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = run()
    if args.write:
        RECEIPT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    elif json.loads(RECEIPT.read_text()) != report:
        raise SystemExit("Posted polarization experiment differs from its receipt")
    print("Verified both archived routes, the 81-setting menu and the matched-admission controls.")
