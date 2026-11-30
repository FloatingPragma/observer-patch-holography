"""Compare an oriented charge probe with the archived X-donor booking record."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..electron_spin_charge import charge_readout
from ..native_charge_release.measure import stock
from ..spectator_work_meter import enrolled, lab


RECEIPT = Path(__file__).with_name("receipt.json")
TOL = 2e-12
OCCUPIED = np.repeat([0, 1], 3)
QUADRATURES = np.array([[1, -1j], [1, 1j]]) / np.sqrt(2)


def booking_histories(owners, words, frames, original):
    """Rebook conditional histories with the original independent uniforms."""
    x, y = frames[0, lab.PORTS[0], :, :2].T
    experiments = {
        "X": (1, 1, x, None),
        "Y": (1, 1, y, None),
        "source_cleared": (0, 1, x, None),
        "X_peer_cleared": (1, 0, x, None),
        "Y_peer_cleared": (1, 0, y, None),
        "reversed_X": (0, 1, x, x),
        "both_cleared": (0, 0, x, None),
    }
    variants = list(experiments)
    source, receiver = lab.PORTS
    turns = np.array(
        [
            [lab.sim.rotation(p, q, count) for count in range(9)]
            for p, q in (*lab.law.LABELLING, lab.PORTS)
        ]
    )
    np.testing.assert_allclose(turns.imag, 0, rtol=0, atol=TOL)
    np.testing.assert_allclose(turns[:, :, :3, 3:], 0, rtol=0, atol=TOL)
    np.testing.assert_allclose(turns[:, :, 3:, :3], 0, rtol=0, atol=TOL)
    turns = turns.real
    blocks = np.stack((turns[:, :, :3, :3], turns[:, :, 3:, 3:]), axis=1)
    marks = np.broadcast_to(
        (words[:, None] >> np.arange(12)) & 1, (len(variants), 2, 12)
    ).copy()
    stocks = np.broadcast_to(frames[:, :, :, 0], (*marks.shape, 3)).copy()
    for i, (a, b, orbital, remote) in enumerate(experiments.values()):
        marks[i, 0, source] = a
        marks[i, 1, receiver] = b
        stocks[i, 0, source] = orbital
        if remote is not None:
            stocks[i, 1, receiver] = remote

    gateway_bytes = []
    terminal_words = []
    for t in range(1000):
        internal = np.empty((2, 30), np.uint8)
        order = [] if t == 0 else (range(30) if t % 2 == 0 else reversed(range(30)))
        for seam in order:
            p, q = lab.law.LABELLING[seam]
            dot = np.einsum("...i,...i->...", stocks[:, :, p], stocks[:, :, q])
            p_minus = np.where(marks[:, :, p] == marks[:, :, q], (1 - dot**2) / 2, 0.5)
            uniforms = lab.DRAW(t, lab.sim.INTERNAL, seam, owners, 8)
            signs = uniforms[None, ...] < p_minus[..., None]
            internal[:, seam] = np.packbits(
                signs[0], axis=-1, bitorder="little"
            ).ravel()
            counts = signs.sum(axis=-1)
            for port in (p, q):
                native = blocks[seam, marks[:, :, port], counts]
                stocks[:, :, port] = np.einsum(
                    "...ij,...j->...i", native, stocks[:, :, port]
                )
        date = t + 1
        dot = np.einsum("ai,ai->a", stocks[:, 0, source], stocks[:, 1, receiver])
        same_sector = marks[:, 0, source] == marks[:, 1, receiver]
        minus = np.where(same_sector, (1 - dot**2) / 2, 0.5)
        gateway = lab.DRAW(t, lab.sim.EXTERNAL, 1, (owners[0],), 8)[0] < minus[:, None]
        banks = np.packbits(gateway, axis=1, bitorder="little")[:, 0]
        if f"sign{date}" in original:
            archived = np.frombuffer(
                bytes.fromhex(original[f"sign{date}"]), "u1"
            ).reshape(2, 33)
            if t:
                np.testing.assert_array_equal(internal, archived[:, :30])
            np.testing.assert_array_equal(archived[:, 31], np.full(2, banks[0]))
        gateway_bytes.append(banks)
        for owner, port in enumerate(lab.PORTS):
            native = blocks[30, marks[:, owner, port], gateway.sum(axis=1)]
            stocks[:, owner, port] = np.einsum(
                "aij,aj->ai", native, stocks[:, owner, port]
            )
        uniforms = lab.DRAW(t, lab.sim.READER, 0, owners, 24).reshape(2, 2, 12)
        probabilities = 1 - stocks[:, :, None, :, 0] ** 2
        readings = (uniforms[None, ...] < probabilities) @ (1 << np.arange(12))
        if f"click{date}" in original:
            archived = np.frombuffer(
                bytes.fromhex(original[f"click{date}"]), "<u2"
            ).reshape(2, 2)
            np.testing.assert_array_equal(readings[0], archived)
        terminal_words.append(readings[:, 1, :])

    gateway_bytes = np.array(gateway_bytes)
    terminal_words = np.array(terminal_words)
    # The mixed preparations use the identical fair bank at every date. For
    # the forward X and Y arms the marked/clear inventory and the receiver's
    # controls agree too, so the entire external reader tape agrees exactly.
    for key in ("source_cleared", "Y_peer_cleared", "reversed_X"):
        np.testing.assert_array_equal(
            gateway_bytes[:, variants.index(key)], gateway_bytes[:, 3]
        )
    np.testing.assert_array_equal(terminal_words[:, 3, :], terminal_words[:, 4, :])

    def flips(arr, i, j, span):
        return sum(int(k).bit_count() for k in (arr[span, i] ^ arr[span, j]).flat)

    return {
        "dates_per_arm": len(gateway_bytes),
        "dates_held_after_500": 500,
        "terminal_bits_per_date_at_receiver": 24,
        "real_sector_preserving_turns_checked": turns.shape[0] * turns.shape[1],
        "arms": {
            key: {
                "negative_signs": sum(
                    int(mask).bit_count() for mask in gateway_bytes[:, i]
                ),
                "shared_bank_sha256": sha256(gateway_bytes[:, i].tobytes()).hexdigest(),
                "owner_loads_before_and_after_in_coulomb_units": marks[i]
                .sum(axis=-1)
                .tolist(),
            }
            for i, key in enumerate(variants)
        },
        "paired_changes_against_reference": {
            f"{a}_vs_{b}": [
                {
                    "changed_shared_sign_bits": flips(
                        gateway_bytes, variants.index(a), variants.index(b), span
                    ),
                    "changed_receiving_terminal_bits": flips(
                        terminal_words, variants.index(a), variants.index(b), span
                    ),
                }
                for span in (slice(0, 500), slice(500, 1000))
            ]
            for a, b in (
                ("Y", "X"),
                ("source_cleared", "X"),
                ("both_cleared", "X_peer_cleared"),
                ("Y_peer_cleared", "X_peer_cleared"),
                ("reversed_X", "X_peer_cleared"),
            )
        },
    }


def counting_meter(a, b, x, turn, retained):
    """Couple a link pointer to the receiver before and after the service."""
    payload = np.outer(a, b)
    entry_load = int(OCCUPIED[np.argmax(abs(b))])
    entry_source = int(OCCUPIED[np.argmax(abs(a))])
    phase = np.exp(1j * np.pi * OCCUPIED / 2)
    armed = np.stack((payload, payload * phase.conj()[None, :]), axis=-1) / np.sqrt(2)
    if retained:
        reflected = armed.swapaxes(0, 1)
        branches = [
            ((armed + reflected) / 2, np.eye(6)),
            ((armed - reflected) / 2, turn),
        ]
    else:
        branches = [(armed, turn)]
    law = np.zeros((3, 2))
    tags = np.zeros((3, 2))
    for branch, applied in branches:
        after = np.einsum("ai,bj,ijq->abq", applied, applied, branch)
        after[..., 1] *= phase[None, :]
        read = after @ QUADRATURES.T
        witness = (applied @ stock(1, x)).conj()
        for a1 in (0, 1):
            for b1 in (0, 1):
                u, v = slice(3 * a1, 3 * a1 + 3), slice(3 * b1, 3 * b1 + 3)
                record = read[u, v]
                direction = b1 - entry_load
                if direction != entry_source - a1:
                    np.testing.assert_allclose(record, 0, atol=TOL)
                law[direction + 1] += np.sum(abs(record) ** 2, axis=(0, 1))
                if direction == 1:
                    resolved_tag = np.einsum("b,abq->aq", witness[v], record)
                elif direction == -1:
                    resolved_tag = np.einsum("a,abq->bq", witness[u], record)
                else:
                    continue
                tags[direction + 1] += np.sum(abs(resolved_tag) ** 2, axis=0)
    np.testing.assert_allclose(law.sum(), 1, rtol=0, atol=TOL)
    return {
        "displacement_minus_zero_plus_and_pointer_plus_minus": np.round(
            law, 12
        ).tolist(),
        "same_displacement_and_X_at_destination": np.round(tags, 12).tolist(),
        "signed_pointer_mean": round(float(law[:, 0].sum() - law[:, 1].sum()), 12),
    }


def pointer_controls(x, y, peer, posted):
    forward = stock(1, x), stock(0, peer)
    turns = [lab.sim.rotation(*lab.PORTS, n) for n in range(9)]
    phase = np.diag(np.exp(1j * np.pi * OCCUPIED / 2))
    eigenstates = [
        np.array([1, np.exp(1j * np.pi * f / 2)]) / np.sqrt(2) for f in (-1, 0, 1)
    ]
    observed_quadrature = [abs(QUADRATURES @ psi) ** 2 for psi in eigenstates]
    np.testing.assert_allclose(
        observed_quadrature, [[0, 1], [0.5, 0.5], [1, 0]], atol=TOL
    )
    results = {}
    for turn in turns:
        np.testing.assert_allclose(
            phase @ turn @ phase.conj().T, turn, rtol=0, atol=TOL
        )
    for label, (a, b) in {
        "archived": (stock(1, x), stock(1, peer)),
        "forward_X": forward,
        "forward_Y": (stock(1, y), forward[1]),
        "reverse_X": forward[::-1],
        "blank": (stock(0, x), forward[1]),
    }.items():
        for turn in turns:
            result = counting_meter(a, b, x, turn, False)
            np.testing.assert_allclose(
                result["displacement_minus_zero_plus_and_pointer_plus_minus"],
                [[0, 0], [0.5, 0.5], [0, 0]],
                rtol=0,
                atol=TOL,
            )
        results[label] = {
            "ordinary": counting_meter(a, b, x, turns[posted], False),
            "retained": counting_meter(a, b, x, turns[posted], True),
        }
    for k, oriented, tag in (
        ("forward_X", 1, 0.5),
        ("forward_Y", 1, 0),
        ("reverse_X", -1, 0.5),
        ("blank", 0, 0),
        ("archived", 0, 0),
    ):
        control = results[k]["retained"]
        np.testing.assert_allclose(
            control["signed_pointer_mean"], oriented / 2, atol=TOL
        )
        np.testing.assert_allclose(
            np.sum(control["same_displacement_and_X_at_destination"]), tag, atol=TOL
        )
    return {
        "reference_calibration_by_minus_zero_plus_load_pulse": np.round(
            observed_quadrature, 12
        ).tolist(),
        "all_nine_native_postings_checked_per_preparation": True,
        "preparations": results,
    }


def run():
    owners, words, stocks, digest = enrolled()
    receipt = json.loads(lab.RECEIPT.read_bytes())
    archived = receipt["capture"]
    _, _, frames = lab.first_internal(owners)
    bank = np.frombuffer(bytes.fromhex(archived["sign1"]), "u1").reshape(2, 33)
    byte = int(bank[0, 31])
    assert bank[1, 31] == byte == 3
    x, y = frames[0, lab.PORTS[0], :, :2].T
    return {
        "capture_sha256": digest,
        "archive_uri": receipt["uri"],
        "archive_etag": receipt["etag"],
        "rows_and_ports": list(map(list, zip(lab.ROWS, lab.PORTS))),
        "meter_appointment_sweep": 1,
        "original_gateway_byte": byte,
        "source_charge_standard": charge_readout(x),
        "fresh_ordinary_histories": booking_histories(owners, words, frames, archived),
        "counting_field_meter": pointer_controls(
            x, y, stocks[1, lab.PORTS[1]], byte.bit_count()
        ),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif json.loads(RECEIPT.read_bytes()) != result:
        raise SystemExit("Boundary comparison differs from the saved record")
    else:
        print(
            "Verified seven rebooked histories and the oriented, independently tagged boundary meter."
        )


if __name__ == "__main__":
    main()
