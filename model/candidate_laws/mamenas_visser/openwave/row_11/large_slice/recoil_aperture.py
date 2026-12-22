"""Enroll a two-path recoil aperture using the archived level-202 sector words."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law

from .lepton_search import measure as clocks
from .lepton_search.candidate_bridges.screen import ordered_end_pairs

HERE = Path(__file__).resolve().parent / "lepton_search/candidate_bridges"
SEAMS = {frozenset(pair) for pair in law.LABELLING}


def clear_middle(word, entry, exit_):
    return [port for port in range(12) if not (word >> port & 1)
            and frozenset((entry, port)) in SEAMS and frozenset((port, exit_)) in SEAMS]


def eligible(geometry, words):
    results = []
    for path in geometry["paths"]:
        rows, ports = path["owner_rows"], path["ports"]
        if len(path["first_internal_relay"]) != 3 or len(path["second_internal_relay"]) != 3:
            continue
        first, last = ordered_end_pairs(rows, ports)
        if first != last:
            continue
        b = clear_middle(int(words[rows[1]]), ports[1], ports[2])
        c = clear_middle(int(words[rows[3]]), ports[3], ports[4])
        if max(len(b), len(c)) > 1:
            results.append((path, b, c))
    return results


def retained_positive(amplitudes, left, right):
    # Within the one-mark basis, the positive SWAP effect averages
    # the two amplitudes and leaves all other marker addresses alone.
    amplitudes[left] = amplitudes[right] = (amplitudes[left] + amplitudes[right]) / 2


def terminal_branches(path, options, phase, vector, *, copy_path=False, quadrature=1j, relay="first"):
    rows, ports = path["owner_rows"], path["ports"]
    source, first_in, first_out, second_in, second_out, terminal = zip(rows, ports, strict=True)
    first_middle = (rows[1], path["first_internal_relay"][1])
    second_middle = (rows[3], path["second_internal_relay"][1])
    chain = (source, first_in, first_middle, first_out, second_in, second_middle, second_out, terminal)
    start = {"first": 1, "second": 4}[relay]
    inlet, _, outlet = chain[start:start + 3]
    x, y = [(inlet[0], port) for port in options]
    sites = chain[:start + 1] + (x, y) + chain[start + 2:]
    assert len(set(sites)) == len(sites) == 9
    amplitude = {site: np.zeros_like(vector, dtype=complex) for site in sites}
    amplitude[source] = vector
    for left, right in (*zip(chain[:start], chain[1:start+1]), (inlet, x), (inlet, y)):
        retained_positive(amplitude, left, right)
    amplitude[y] = amplitude[y] * phase * quadrature
    arms = [amplitude]
    if copy_path:
        marked_path = {site: np.zeros_like(vector) for site in sites}
        marked_path[y] = amplitude[y]
        amplitude[y] = np.zeros_like(vector)
        arms.append(marked_path)
    for arm in arms:
        for left, right in ((x, outlet), (y, outlet), *zip(chain[start+2:], chain[start+3:])):
            retained_positive(arm, left, right)
    return [arm[terminal] for arm in arms]


def aperture(path, options, phase, *, copy_path=False, quadrature=1j, relay="first"):
    branches = terminal_branches(path, options, phase, np.ones(1), copy_path=copy_path,
                                 quadrature=quadrature, relay=relay)
    return sum(float(np.vdot(amplitude, amplitude).real) for amplitude in branches)


def same_arrival_lines(path, options, candidate):
    first, last = candidate["clock_port_pairs"]
    observations = []
    for setting in candidate["replicated_settings"]:
        source_frame, gap = clocks.spectrum(*first, setting)[1]
        terminal_frame, terminal_gap = clocks.spectrum(*last, setting)[1]
        assert first == last and gap == terminal_gap > 0
        for phase, expected in ((1, 2**-14), (1j, 2**-15), (-1j, 2**-15), (-1, 0)):
            # Columns carry the three independently prepared source lines.
            arrival, = terminal_branches(path, options, phase, source_frame[3:], quadrature=1)
            transition = abs(terminal_frame[3:].conj().T @ arrival) ** 2
            np.testing.assert_allclose(transition, expected * np.eye(3), atol=1e-17, rtol=0)
            observations.append({"setting": setting, "phase_real_imag": [phase.real, phase.imag],
                                 "gap_radians_per_endpoint_booking": gap,
                                 "joint_arrival_and_same_rung_probability": expected,
                                 "joint_arrival_and_changed_rung_probability": 0})
    return observations


def run(words_path):
    receipt = json.loads((HERE / "bridge-geometry.json").read_bytes())
    recorded = json.loads((HERE / "bridge-bookings.json").read_bytes())
    digest = sha256(words_path.read_bytes()).hexdigest()
    if digest != receipt["sector_words_sha256"]:
        raise ValueError("Sector words differ from the 10M bridge census")
    words = np.memmap(words_path, dtype="<u2", mode="r")
    routes = eligible(receipt, words)
    certified = {item["path"]["owner_rows"][0]: item for item in recorded["candidates"]
                 if item["same_ordered_clock_pair"] and item["replicated_settings"]
                 and item["all_leg_traces"]}
    path, b, c = next((path, b, c) for path, b, c in routes
                      if path["owner_rows"][0] in certified and len(b) == 2)
    probabilities = {
        "coherent_opposite_phase": [aperture(path, b, phase) for phase in (1j, -1j)],
        "route_recorded_opposite_phase": [aperture(path, b, phase, copy_path=True)
                                         for phase in (1j, -1j)],
    }
    assert probabilities == {"coherent_opposite_phase": [0, 2**-14],
                             "route_recorded_opposite_phase": [2**-15, 2**-15]}
    tested_relays = 0
    for route, first, second in routes:
        for relay, options in (("first", first), ("second", second)):
            if len(options) == 2:
                probabilities_by_phase = [aperture(route, options, phase, relay=relay, quadrature=1)
                                          for phase in (1, 1j, -1j, -1)]
                assert probabilities_by_phase == [2**-14, 2**-15, 2**-15, 0]
                tested_relays += 1
    return {"archive_words_sha256": digest,
            "eligible_equal_generator_seven_contact_bridges_with_alternative": [
                route["owner_rows"][0] for route, _, _ in routes
            ],
            "tested_bridge": path, "first_clear_middle_options": b, "second_clear_middle_options": c,
            "two_arm_arrival_and_all_positive_sign_probabilities": probabilities,
            "relays_tested_without_quadrature_plate": tested_relays,
            "tested_bridge_joint_phase_and_rung_reads": same_arrival_lines(
                path, b, certified[path["owner_rows"][0]])}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("words", type=Path)
    print(json.dumps(run(parser.parse_args().words), indent=2))
