"""Read the full spatial turn of the original, gauge-dressed X arrival."""

import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag
from sympy import Rational, eye, ones, zeros

from model.experiments.mamenas_visser_family_measurements.electron_prediction.identity import __main__ as spatial

from .....observer_atlas.smart_batch.records import counts, radius
from ..direct_x_arrival import booking
from ..electron_spin_charge import charge_readout
from ..persistent_x_loop.__main__ import archive_panels, lab
from ..shared_gauge_link.__main__ import dressed_exchange, exchange, local_turn, ready, tag
from ..x_gauss_endpoint_ruler.__main__ import portal_rulers, serial


OUT = Path(__file__).with_name("receipt.json")
HOME, RECEIVER = 8, 9
SEEDS = (111509, 111521)
STARTS = 2**21
TOL = 2e-11
SEAMS = tuple(lab.law.LABELLING)
FACES = tuple(v for v in combinations(range(12), 3) if all(edge in SEAMS for edge in combinations(v, 2)))


def transported_preparations():
    frame, clear, turn, appointment = booking()
    assert (appointment["source"], appointment["clear_receiver"], appointment["sweep"]) == (HOME, RECEIVER, 2)
    assert appointment["posted_bank_hex"] == "41"
    assert charge_readout(frame[:, 0])["source_minus_clear_reference_coulomb_units"] == 1
    swap = dressed_exchange()
    incoming = ready(tag(frame[:, 0], True), tag(clear, False))
    moved = exchange(incoming, swap)
    no_transport = local_turn(incoming, turn)
    np.testing.assert_array_equal(no_transport[:3, 3:, 2], 0)
    orthogonal = ready(tag(frame[:, 1], True), tag(clear, False))
    result = []
    for sign in (1, -1):
        branch = (incoming + sign*moved) / 2
        y_control = (orthogonal + sign*exchange(orthogonal, swap)) / 2
        x_at_receiver, clear_at_home = frame[:, 0], clear
        if sign < 0:
            branch = local_turn(branch, turn)
            y_control = local_turn(y_control, turn)
            x_at_receiver = turn[3:, 3:] @ x_at_receiver
            clear_at_home = turn[:3, :3] @ clear_at_home
        selected = branch[:3, 3:, 2]
        np.testing.assert_allclose(selected, sign*np.outer(clear_at_home, x_at_receiver)/2, atol=TOL, rtol=0)
        np.testing.assert_allclose(np.linalg.norm(y_control[:3, 3:, 2] @ x_at_receiver.conj())**2, 0, atol=TOL)
        stocks = [tag(np.eye(3)[0], False) for _ in range(12)]
        stocks[HOME] = tag(clear_at_home, False)
        stocks[RECEIVER] = tag(x_at_receiver, True)
        result.append((stocks, float(np.linalg.norm(selected)**2)))
    return appointment, result


def sourced_fields(boundary, curl, points):
    """Retain the full one-hop electric and two-time magnetic read."""
    current = zeros(30, 1)
    current[SEAMS.index((HOME, RECEIVER))] = 1
    h = Rational(1, 4)
    a0 = zeros(30, 1)
    a1 = -h * points[:, HOME]
    a2 = 2*a1 - a0 + h**2 * (-current/h - curl.T*curl*a1)
    electric = (a1-a2)/h
    magnetic = [curl*a1, curl*a2]
    assert boundary*electric == eye(12)[:, RECEIVER] - ones(12, 1)/12
    work = (electric + points[:, HOME]).dot(current)/2
    assert work == Rational(19, 60)
    return current, electric, magnetic, work


def permuted_array(items, permutation):
    """Move oriented links or faces together with the registered port labels."""
    action = zeros(len(items))
    indices = {sites: i for i, sites in enumerate(items)}
    for i, sites in enumerate(items):
        image = [int(permutation[p]) for p in sites]
        inversions = sum(a > b for a, b in combinations(image, 2))
        action[indices[tuple(sorted(image))], i] = (-1)**inversions
    assert action.T * action == eye(len(items))
    return action


def calibrated_words():
    group = spatial.actions()
    physical_axes = lab.law.port_vectors()[0]
    five = next(item for item in group if item[0][HOME] == HOME
                and abs(np.trace(item[1]) - (1 + np.sqrt(5))/2) < TOL
                and spatial.Rotation.from_matrix(item[1]).as_rotvec() @ physical_axes[HOME] > 0)
    x, y = [next(item for item in group if np.allclose(item[1], matrix, atol=TOL, rtol=0))
            for matrix in (np.diag([1, -1, -1]), np.diag([-1, 1, -1]))]
    return {"turn_2pi": [(five, 1)]*5, "turn_4pi": [(five, 1)]*10,
            "perpendicular_commutator": [(x, 1), (y, 1), (x, -1), (y, -1)]}, five


def sample_spinor(rotation):
    vector = spatial.Rotation.from_matrix(rotation).as_rotvec()
    angle = np.linalg.norm(vector)
    axes = np.einsum("i,ijk->jk", vector/angle, spatial.PAULI)
    return np.cos(angle/2)*np.eye(2) - 1j*np.sin(angle/2)*axes


def rotate_word(word, five, stock, current, electric, magnetic, boundary, curl):
    paths = [[HOME, RECEIVER]]
    material = list(stock)
    current_next, electric_next, magnetic_next = current, electric, magnetic
    scalar, spinor = 1+0j, np.eye(2, dtype=complex)
    material_turn = np.eye(6)
    net = np.arange(12)
    for item, inverse in word:
        permutation, clear_frame, mark_frame = item
        rotation = block_diag(clear_frame, mark_frame)
        lift = sample_spinor(clear_frame)
        if inverse < 0:
            permutation, rotation, lift = np.argsort(permutation), rotation.T, lift.conj().T
        material_turn = rotation @ material_turn
        spinor = lift @ spinor
        if item is five:
            scalar *= np.exp(inverse*1j*np.pi/5)
        faces, seams = (permuted_array(items, permutation) for items in (FACES, SEAMS))
        port_basis = eye(12)[:, list(map(int, permutation))]
        assert boundary*seams == port_basis*boundary and curl*seams == faces*curl
        updated = [None]*12
        for p, destination in enumerate(permutation):
            updated[destination] = rotation @ material[p]
        material = updated
        current_next, electric_next = seams*current_next, seams*electric_next
        magnetic_next = [faces*v for v in magnetic_next]
        net = permutation[net]
        paths.append([int(net[HOME]), int(net[RECEIVER])])
        assert boundary*electric_next == eye(12)[:, paths[-1][1]] - ones(12, 1)/12
        np.testing.assert_allclose([np.linalg.norm(v[3:])**2 for v in material],
                                   np.eye(12)[paths[-1][1]], atol=TOL, rtol=0)
    np.testing.assert_array_equal(net, np.arange(12))
    np.testing.assert_allclose(material_turn, np.eye(6), atol=TOL, rtol=0)
    assert current_next == current and electric_next == electric and magnetic_next == magnetic
    assert len({pair[1] for pair in paths}) > 1
    np.testing.assert_allclose(material, stock, atol=TOL, rtol=0)
    assert charge_readout(material[RECEIVER][3:])["source_minus_clear_reference_coulomb_units"] == 1
    # All twelve transported stocks contribute. The field records also
    # return exactly, so their orthogonal readout factors contribute one.
    overlap = np.prod([np.vdot(a, b) for a, b in zip(stock, material, strict=True)])
    reference = np.array([1, 1j]) / np.sqrt(2)
    return paths, {"dressed_X": overlap, "scalar_phase_control": overlap*scalar,
                   "independent_spinor_control": np.vdot(reference, spinor @ reference),
                   "path_copied": 0j}


def record_banks(arms):
    stations = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        results = {}
        for word, controls in arms.items():
            results[word] = {}
            for arm, overlap in controls.items():
                rows = []
                for signed in (overlap.real, overlap.imag):
                    plus = float(np.clip((1 + signed)/2, 0, 1))
                    # Both retained sign histories deliver the same phase
                    # relative to their own calibrated same-sign bypass.
                    bank = counts(rng, [plus/4, (1-plus)/4, plus/4, (1-plus)/4, .5], STARTS)
                    kept = int(bank[:-1].sum())
                    contrast = float((bank[0] - bank[1] + bank[2] - bank[3])/kept)
                    error = radius(kept, width=2)
                    assert abs(contrast - signed) <= error
                    rows.append({"signed_dial": contrast, "radius": error,
                                 "counts_plus_then_minus_branch_each_two_fringe_signs_then_refused": bank.tolist()})
                results[word][arm] = rows
        stations.append({"seed": seed, "fringes_real_then_imaginary": results})
    return stations


def run():
    _, archive = archive_panels()
    appointment, branches = transported_preparations()
    assert archive["capture_sha256"] == appointment["capture_sha256"]
    np.testing.assert_allclose([prob for _, prob in branches], [.25, .25], atol=TOL, rtol=0)
    boundary, curl, _, points = portal_rulers()
    current, electric, magnetic, work = sourced_fields(boundary, curl, points)
    words, five = calibrated_words()
    signs = {"turn_2pi": (1, -1, -1, 0), "turn_4pi": (1, 1, 1, 0),
             "perpendicular_commutator": (1, 1, -1, 0)}
    paths, arms = {}, {}
    for name, word in words.items():
        for stock, _ in branches:
            paths[name], arms[name] = rotate_word(word, five, stock, current, electric, magnetic, boundary, curl)
            np.testing.assert_allclose(list(arms[name].values()), signs[name], atol=TOL, rtol=0)
    return serial({
        "archive": archive, "source_appointment": appointment,
        "charged_X_arrival_and_signed_link_rate": .5, "ordinary_arrival_rate": 0,
        "port_paths_before_and_after_each_rotation": paths, "signed_arrival_current": list(current),
        "arrived_electric_and_two_time_magnetic": [list(electric), *map(list, magnetic)], "initial_link_work": work,
        "exact_fringe_by_arm": {name: dict(zip(arms[name], values, strict=True)) for name, values in signs.items()},
        "starts_per_detector": STARTS, "stations": record_banks(arms),
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = run()
    if parser.parse_args().write:
        OUT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    elif json.loads(OUT.read_text()) != result:
        raise SystemExit("Whole spatial turn on the original dressed X differs from the receipt")
    print("Verified the charge-tagged X arrival, full spatial turn and both phase controls.")


if __name__ == "__main__":
    main()
