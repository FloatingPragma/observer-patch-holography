"""Synthesize proper port-chart actions using registered Mamenas–Visser turns.

The focal port receives the five internal bookings in the archived alternating
order for six sweeps. Each word supplies its own bounded public contrasts.
It is a controlled operation on sharp material in either triplet. Actual 10M
bookings used eight SWAP signs to choose each contrast. The material-frame
action of a calibrated word alone does not identify an accepted overlap path.
"""

import json
from collections import deque

import numpy as np
from scipy.linalg import block_diag

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.gauge_symmetry.__main__ import actions
from ...row_22.lean_10m_evidence.collective_readout import recorded_owners
from ...row_29.lean_10m_evidence.shared_polarimeter import booked_words, reciprocal


# Each row is a sweep in service order. Independent native matrix exponentials
# below verify these fitted control settings without running the optimizer.
ORDER_FIVE = (
    (0, 5, 6, 3, 2, 11, 8, 1, 9, 4, 7, 10),
    (
        (1.12816096686572, 0.47431340399397, 0.73556105129603, 0.03192787756167, 1.40670989124066),
        (1.36080787144613, 0.03842879744778, 1.41421227218360, 0.82291907468887, 0.04613434884717),
        (0.18918080747172, 0.62501232369132, 0.39624256580912, 0.19936786015751, 0.30548652619531),
        (0.46066526644560, 0.16488062068320, 1.24223633399119, 1.41115368750430, 0.24219512416366),
        (0.26576943296346, 1.11707571513784, 0.00000178624733, 1.19862428862595, 0.52552096228817),
        (0.63703905666871, 0.99806505495874, 1.37495713658813, 1.41408890884700, 0.99586874384948),
    ),
)
ORDER_TWO = (
    (1, 0, 3, 2, 6, 7, 4, 5, 11, 10, 9, 8),
    (
        (1.40670969847772, 0.02160060813229, 0.23579846713018, 0.03621668955271, 0.56492009802632),
        (0.53194588104088, 1.24329879127044, 0.00000318450129, 0.65750211591529, 1.35744994429960),
        (1.22259451074260, 0.51021383150143, 0.13503742714629, 1.40319100045118, 1.22633095183509),
        (1.05663328115247, 1.41123950792977, 0.34056956510099, 1.33826011435212, 1.38777103646855),
        (1.41055238836377, 1.22303755969597, 0.11418378927898, 1.40437930277875, 0.08029640697020),
        (0.09284020396200, 1.37903033590488, 0.01227515669241, 1.40907194559435, 1.23121300555895),
    ),
)


def replay_port_zero(sweeps, *, eight_shot=False):
    """Apply the supplied settings to the registered first and second triplets."""
    incident = [edge for edge in law.LABELLING if 0 in edge]
    discrete = np.sqrt(np.minimum(2.0, np.arange(9) / 2))
    turn = np.eye(6)
    for t, row in enumerate(sweeps):
        for edge, setting in zip(incident[::1 if t % 2 == 0 else -1], row, strict=True):
            if not law.CONTRAST_RANGE[0] <= setting <= law.CONTRAST_RANGE[1]:
                raise ValueError("Control setting outside the registered contrast range")
            if eight_shot:
                setting = discrete[np.argmin(abs(discrete - setting))]
            turn = law.seam_unitary(law.cell_seam_terms(edge), setting) @ turn
    return turn


def discrete_axes():
    """Check the two axial circles generated densely by a maximum-count booking.

    In turns, the sum and difference of the triplet angles are sqrt(15)/20
    and sqrt(3)/20. The independent radicals imply that no nonzero integer
    character annihilates the pair modulo one. Repetitions are dense on its
    two-torus. Two nonparallel incident axes in each block therefore generate
    SO(3) x SO(3) in closure. Selective repetition keeps the other bookings
    idle at zero contrast. Density does not bound the number of sweeps.
    """
    golden = (1 + np.sqrt(5)) / 2
    angles = np.array([golden, golden - 1]) * np.sqrt(3) / 20
    axes = []
    for edge in [e for e in law.LABELLING if 0 in e][:2]:
        turn = law.seam_unitary(law.cell_seam_terms(edge), np.sqrt(2)).real
        blocks = np.array([turn[:3, :3], turn[3:, 3:]])
        observed = np.arccos((np.trace(blocks, axis1=1, axis2=2) - 1) / 2) / (2 * np.pi)
        np.testing.assert_allclose(observed, angles, rtol=0, atol=1e-14)
        axial = blocks[:, [2, 0, 1], [1, 2, 0]] - blocks[:, [1, 2, 0], [2, 0, 1]]
        axes.append(axial / np.linalg.norm(axial, axis=1, keepdims=True))
    cross = np.linalg.norm(np.cross(*axes), axis=1)
    assert np.all(cross > 0.1)
    return {"maximum_count_angles_in_turns": angles.tolist(), "axis_cross_norms": cross.tolist()}


def retained_return(pulses):
    """Carry either sharp qutrit to the peer, turn it, then bring it home.

    Both archived endpoints were first-sector. Prepare an opposite-sector
    host for the chosen target, retain the compared pair, select +SWAP,
    then select the exchanged sector flags on each leg. All other center
    bookings are held at zero to return the host in its original frame.
    """
    owners = recorded_owners()
    center = next(o for o in owners if o["reported_row"] == 7940505)
    slot = next(i for i, (p, _) in enumerate(center["gateways"]) if p == 3)
    peer, remote_port, peer_slot = reciprocal(center, slot, [o for o in owners if o is not center])
    assert (peer["reported_row"], remote_port) == (7940506, 0)
    assert center["sector_word"] >> 3 & 1 == peer["sector_word"] >> remote_port & 1 == 0
    shared = booked_words(center)[:, 30 + slot]
    np.testing.assert_array_equal(shared, booked_words(peer)[:, 30 + peer_slot])
    pair = center["gateways"][slot][1]
    native = law.generators(*law.port_vectors())
    mean, bracket = law.seam_terms(native[pair[0]], native[pair[1]])
    assert not np.any(mean) and not np.any(bracket)

    ident = np.eye(6)
    swap = np.eye(36).reshape(6, 6, 6, 6).transpose(1, 0, 2, 3).reshape(36, 36)
    plus = (np.eye(36) + swap) / 2
    worst = 0.0
    for permutation, turn in pulses:
        for sector in (0, 1):
            start = np.kron(law.SECTORS[sector], law.SECTORS[1 - sector])
            away = np.kron(law.SECTORS[1 - sector], law.SECTORS[sector])
            # Full operators establish the same return on inputs entangled
            # with arbitrary external references and for an unknown host.
            there = away @ plus @ start
            back_home = start @ plus @ away
            np.testing.assert_allclose(there, swap @ start / 2, atol=0, rtol=0)
            back = back_home @ np.kron(ident, turn) @ there
            expect = np.kron(turn, ident) @ start / 4
            worst = max(worst, float(np.max(abs(back - expect))))
            np.testing.assert_allclose(back.conj().T @ back, start / 16, atol=1e-13)
            # Read the returned target on a sharp port-axis projector, for
            # all 12 requested directions including their antipodal even part.
            block = turn[3 * sector : 3 * sector + 3, 3 * sector : 3 * sector + 3]
            vectors = law.port_vectors()[sector]
            basis = vectors / np.linalg.norm(vectors, axis=1, keepdims=True)
            analyzers = np.einsum("pi,pj->pij", basis, basis)
            np.testing.assert_allclose(block @ analyzers @ block.conj().T, analyzers[permutation], atol=1e-11)
    assert worst < 1e-13
    return {
        "source_peer_rows": [center["reported_row"], peer["reported_row"]],
        "source_peer_ports": [3, remote_port],
        "matching_original_bank_bytes": len(shared),
        "controlled_two_crossing_success_per_sharp_stock": 1 / 16,
        "two_generators_sharp_axis_checks": 2 * 2 * 12,
        "maximum_return_operator_error": worst,
    }


def audit():
    expected = {tuple(p): block_diag(a, b) for p, a, b in actions()}
    controls = (ORDER_FIVE, ORDER_TWO)
    pulses = [(np.asarray(perm), replay_port_zero(settings)) for perm, settings in controls]
    rounded_errors = [
        float(np.max(abs(replay_port_zero(settings, eight_shot=True) - expected[permutation])))
        for permutation, settings in controls
    ]
    # Compose the physical turn and the expected port permutation in the same order.
    identity = tuple(range(12))
    known = {identity: np.eye(6)}
    queue = deque([identity])
    while queue:
        previous = queue.popleft()
        for permutation, turn in pulses:
            after = tuple(permutation[list(previous)])
            if after not in known:
                known[after] = turn @ known[previous]
                queue.append(after)
    if set(known) != set(expected) or len(known) != 60:
        raise ValueError("The two material words do not reach all proper charts")
    currents = np.array(law.generators(*law.port_vectors()))
    frame_error = max(float(np.max(abs(turn - expected[p]))) for p, turn in known.items())
    covariance_error = max(
        float(np.max(abs(turn @ currents @ turn.conj().T - currents[list(p)])))
        for p, turn in known.items()
    )
    if max(frame_error, covariance_error) > 1e-10:
        raise ValueError("Material chart action differs from its port permutation")
    return {
        "proper_charts": len(known),
        "native_port_conjugations": len(known) * len(currents),
        "internal_bookings_per_generator": 30,
        "maximum_matrix_entry_error_across_charts": frame_error,
        "maximum_port_conjugation_error": covariance_error,
        "nearest_eight_shot_maximum_entry_errors_order_five_two": rounded_errors,
        "eight_shot_reachability": discrete_axes(),
        "controlled_return_on_archived_bridge": retained_return(pulses),
    }


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
