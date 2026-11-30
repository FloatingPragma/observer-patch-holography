"""Read a supplied split exchange pointer with two local comparison instruments."""

import argparse
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..live_comparison_specimen import __main__ as upstream

HERE = Path(__file__).parent
OUT = HERE / "records.json"
SHOTS = 2**17
TOL = 2e-11
RUNG = np.arange(3)
SIGN = np.array([1, -1])
OUTCOME = np.array([1, -1, 0])
POINTER_PARITY = np.outer(SIGN, SIGN)
MATERIAL_PARITY = np.outer(OUTCOME, OUTCOME)
POINTER_STATES = np.eye(4)
UNIT = np.eye(9)
SWAP = UNIT.reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
COLD = np.diag([1, 0, 0])
RIGHT_ENERGY = np.kron(np.eye(3), np.diag(RUNG))
TOTAL_ENERGY = RIGHT_ENERGY + np.kron(np.diag(RUNG), np.eye(3))
JOINT_CURRENT = 1j * (RIGHT_ENERGY @ SWAP - SWAP @ RIGHT_ENERGY)
ARMS = ("XX", "XY", "YX", "dephased_XY", "source_removed_XY", "ordinary_XY")


def phase_vectors(axis, lower, upper, dimension):
    basis = np.eye(dimension)
    twist = 1 if axis == "X" else 1j
    return [
        *((basis[lower] + s * twist * basis[upper]) / np.sqrt(2) for s in SIGN),
        *(basis[i] for i in range(dimension) if i not in (lower, upper)),
    ]


def effects(vectors):
    return [np.outer(v, v.conj()) for v in vectors]


def material_reports(axis_pair, lower, upper):
    left, right = (effects(phase_vectors(axis, lower, upper, 3)) for axis in axis_pair)
    return np.array([[np.kron(a, b) for b in right] for a in left])


def split_pointer(pair, swapped_route, setting, dephased):
    """Write the keep/SWAP routes into two addressable bits and read them locally."""
    routes = [
        np.kron(POINTER_STATES[0, :, None], UNIT),
        np.kron(POINTER_STATES[3, :, None], swapped_route),
    ]
    if dephased:
        joint = sum(route @ pair @ route.conj().T / 2 for route in routes)
    else:
        isometry = sum(routes) / np.sqrt(2)
        joint = isometry @ pair @ isometry.conj().T
    left, right = [phase_vectors(axis, 0, 1, 2) for axis in setting]
    return np.array(
        [
            [
                np.kron(np.kron(a, b)[None, :], UNIT).conj()
                @ joint
                @ np.kron(np.kron(a, b)[:, None], UNIT)
                for b in right
            ]
            for a in left
        ]
    )


def joint_law(branches, readers):
    return np.einsum("klij,abji->klab", branches, readers).real


def regroup(law):
    return float(np.einsum("ij,kl,ijkl->", POINTER_PARITY, MATERIAL_PARITY, law))


def recovered_current(parities):
    return sum(n * (xy - yx) / 2 for n, (xy, yx) in zip((1, 2), parities, strict=True))


def source_from_reads(booking, orientation):
    at_launch = np.array(booking["source_phase_X_Y_at_launch"])
    x, y = at_launch[:, 0] - at_launch[:, 1]
    diagonal = booking["outcomes"]["ordinary"]["left_and_right_rung_probabilities"][
        orientation
    ]
    source = np.diag(diagonal).astype(complex)
    source[1, 2], source[2, 1] = (x - 1j * y) / 2, (x + 1j * y) / 2
    np.testing.assert_allclose(source.trace(), 1, atol=TOL, rtol=0)
    return source / source.trace()


def observe(booking, orientation, opened, arm, seed):
    packet = source_from_reads(booking, orientation)
    admitted = booking["positive_band_admission_and_ground_refusal"][0]
    pair = np.kron(packet, COLD) if orientation == 0 else np.kron(COLD, packet)
    if arm == "source_removed_XY":
        pair = np.kron(COLD, COLD)
    routes_open = opened and arm != "ordinary_XY"
    branches = split_pointer(
        pair, SWAP if routes_open else UNIT, arm[-2:], arm == "dephased_XY"
    )
    pooled = branches.sum(axis=(0, 1))
    expected = (pair + SWAP @ pair @ SWAP) / 2 if routes_open else pair
    np.testing.assert_allclose(pooled, expected, atol=TOL, rtol=0)

    if arm == "XX" and opened:
        for i, a in enumerate(SIGN):
            for j, b in enumerate(SIGN):
                sharp = (UNIT + a * b * SWAP) / 2
                np.testing.assert_allclose(
                    branches[i, j], sharp @ pair @ sharp / 2, atol=TOL, rtol=0
                )
    elif arm[-2:] in ("XY", "YX"):
        for branch in branches.reshape(4, 9, 9):
            np.testing.assert_allclose(branch.trace(), 0.25, atol=TOL, rtol=0)
            for endpoint in (0, 1):
                shaped = branch.reshape(3, 3, 3, 3)
                total = pooled.reshape(3, 3, 3, 3)
                k = 1 - endpoint
                np.testing.assert_allclose(
                    4 * np.trace(shaped, axis1=k, axis2=k + 2),
                    np.trace(total, axis1=k, axis2=k + 2),
                    atol=TOL,
                    rtol=0,
                )

    rng = np.random.default_rng(seed)
    exact, repetitions, estimated = [], [], []
    for n in (1, 2):
        pair_of_laws = [
            joint_law(branches, material_reports(order, 0, n)) for order in ("XY", "YX")
        ]
        for law in pair_of_laws:
            for kept_pointer in ("i", "j"):
                unjoined = np.einsum(f"kl,ijkl->{kept_pointer}", MATERIAL_PARITY, law)
                np.testing.assert_allclose(unjoined, 0, atol=TOL, rtol=0)
        row = [counts(rng, law, SHOTS) for law in pair_of_laws]
        exact.append([regroup(law) for law in pair_of_laws])
        estimated.append([regroup(bank) / SHOTS for bank in row])
        repetitions.append([bank.ravel().tolist() for bank in row])
    reported = recovered_current(exact)
    observed = recovered_current(estimated)
    bound = 3 * radius(SHOTS, width=2)
    assert abs(reported - observed) <= bound

    measured_current = 0
    for i, a in enumerate(SIGN):
        for j, b in enumerate(SIGN):
            measured_current += a * b * np.trace(branches[i, j] @ JOINT_CURRENT).real
    np.testing.assert_allclose(reported, measured_current, atol=TOL, rtol=0)
    target = 0
    if opened and arm in ("XY", "YX"):
        target = (-1) ** (orientation + 1) * (packet.diagonal().real @ RUNG)
    np.testing.assert_allclose(reported, target, atol=TOL, rtol=0)

    paired_energy_law = pooled.diagonal().real.reshape(3, 3)
    expect_arm = {
        "ordinary_XY": "ordinary",
        "source_removed_XY": "source_removed",
    }.get(arm, "exchange_coin")
    base = booking["outcomes"][expect_arm]
    np.testing.assert_allclose(
        paired_energy_law, base["joint_rung_law"], atol=TOL, rtol=0
    )
    reference = np.array(base["left_and_right_phase_X_Y_plus_minus_ground"])
    endpoint_phase = []
    for axis in ("X", "Y"):
        # Move the unused lower rung back to the ground column in the local law.
        result = joint_law(branches, material_reports(axis * 2, 1, 2)).sum(axis=(0, 1))
        endpoint_phase.append([result.sum(axis=1), result.sum(axis=0)])
    np.testing.assert_allclose(
        np.array(endpoint_phase).transpose(1, 0, 2), reference, atol=TOL, rtol=0
    )
    pickup = 1 - orientation
    mean_gain = admitted * (paired_energy_law.sum(axis=1 - pickup) @ RUNG)
    np.testing.assert_allclose(
        mean_gain,
        0.5 if routes_open and arm != "source_removed_XY" else 0,
        atol=TOL,
        rtol=0,
    )
    return {
        "signed_current_given_admission": round(reported, 10),
        "signed_current_per_enrolled_source": round(admitted * reported, 10),
        "signed_current_from_draws_given_admission": round(observed, 10),
        "pickup_per_enrolled_source": round(mean_gain, 10),
        "joint_pointer_counts_by_rung_and_analyzer": repetitions,
    }


def acquire():
    np.testing.assert_array_equal(TOTAL_ENERGY @ SWAP, SWAP @ TOTAL_ENERGY)
    source_data = json.loads(upstream.OUT.read_text())
    panels = []
    for date in source_data["held"]:
        for word_number, (word, scope) in enumerate(date["held_words"].items()):
            for orientation, waits in scope["controls"].items():
                for dwell, times in waits.items():
                    for t in (1, 3, 4):
                        booking = times[str(t)]
                        keys = [
                            date["date"],
                            word_number,
                            int(orientation),
                            int(dwell),
                            t,
                        ]
                        results = {
                            arm: observe(
                                booking,
                                int(orientation),
                                t > int(dwell),
                                arm,
                                [777940, *keys, i],
                            )
                            for i, arm in enumerate(ARMS)
                        }
                        panels.append(
                            {"booking": keys, "word_label": word, "readings": results}
                        )
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "prior_preparation_meter_sha256": digest(upstream.OUT),
        "archive_ordinary_bits": source_data["archive_comparison_and_terminal_bits"],
        "raw_shape": [2, 2, 3, 3],
        "independent_draws_per_rung_and_analyzer": SHOTS,
        "simultaneous_conditional_current_radius": round(
            3 * radius(SHOTS, width=2), 12
        ),
        "panels": panels,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = json.dumps(acquire(), allow_nan=False, separators=(",", ":")) + "\n"
    if parser.parse_args().write:
        OUT.write_text(data)
    elif data != OUT.read_text():
        raise SystemExit("The split comparison pointer receipt differs from replay")
    print("Verified the split pointer records and held matched source controls")
