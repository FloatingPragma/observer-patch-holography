"""Look for the sign of a calibrated weak ladder in the next native shared booking."""

from collections import defaultdict
import gzip
from hashlib import sha256
import json
from math import comb
from pathlib import Path

import numpy as np

from ..lepton_search import singleton_roles as roles
from ..lepton_search import shared_spectators
from .particle_family_readout import marked_chart, recorded_owners


RESULT = Path(__file__).with_name("weak-gateway-sign.json")


def two_bits(prob):
    return np.column_stack([(1 - prob)**2, 2 * prob * (1 - prob), prob**2])


def joint(ports, donors, peers, instrument):
    """P(shared minus count, donor and peer two-reader click counts) per original start."""
    out = np.zeros((len(donors), 9, 3, 3))
    for operation in instrument:
        branch = donors @ operation.T
        weight = np.sum(abs(branch)**2, axis=1)
        normalized = np.divide(branch, np.sqrt(weight)[:, None], out=np.zeros_like(branch),
                               where=weight[:, None] > 0)
        minus = np.clip((1 - abs(np.sum(peers * normalized, axis=1))**2) / 2, 0, 1)
        for n in range(9):
            bank = comb(8, n) * minus**n * (1 - minus)**(8 - n)
            turn = roles.sim.rotation(*ports, n)[3:, 3:].real
            p = np.clip(1 - abs(normalized @ turn[0])**2, 0, 1)
            q = np.clip(1 - (peers @ turn[0])**2, 0, 1)
            out[:, n] += np.einsum("i,ij,ik->ijk", weight * bank, two_bits(p), two_bits(q))
    np.testing.assert_allclose(out.sum(axis=(1, 2, 3)), 1, atol=4e-13, rtol=0)
    return out


def run():
    _, settings, chart = marked_chart(recorded_owners()[0])
    tx, ty, tz = [1j * roles.law.hat(a) for a in chart]
    plus = (tx + 1j * ty) / np.sqrt(2)
    minus = (tx - 1j * ty) / np.sqrt(2)
    instruments = []
    for op in (plus, minus):
        no = np.eye(3) - op.conj().T @ op
        np.testing.assert_allclose(no @ no, no, atol=1e-13)
        instruments.append((op, no))
    np.testing.assert_allclose(plus, -minus.conj(), atol=1e-14)
    np.testing.assert_allclose(instruments[0][1], instruments[1][1].conj(), atol=1e-14)
    circular = np.linalg.eigh(tz)[1][:, -1]
    packet = roles.HERE / "archive-donors.json.gz"
    donors = json.loads(gzip.decompress(packet.read_bytes()))
    groups, owners = defaultdict(list), set()
    for donor in donors:
        g = donor["marked_gateway"]
        if not g or not g["receiver_in_reported_core"] or g["receiver_clear"]:
            continue
        a, b = int(donor["owner"]), int(g["receiver"])
        p, q = donor["marked_port"], g["receiver_port"]
        groups[(p, q) if a < b else (q, p)].append((a, p, b, q))
        owners.update((a, b))
    owners = sorted(owners)
    lookup = {o: i for i, o in enumerate(owners)}
    words, _, frames = roles.first_internal(owners)
    capture = json.loads(shared_spectators.RECEIPT.read_bytes())["capture"]
    raw_owners = bytes.fromhex(capture["owners"])
    target_id = int.from_bytes(raw_owners[:52], "big")
    target_peer = int.from_bytes(raw_owners[52:], "big")
    shared = np.frombuffer(bytes.fromhex(capture["sign1"]), "u1").reshape(2, 33)[:, 31]
    assert shared[0] == shared[1]
    active_count = int(shared[0]).bit_count()
    raw = np.frombuffer(bytes.fromhex(capture["click1"]), "<u2").reshape(2, 2)
    hits = [int(((row >> port) & 1).sum()) for row, port in zip(raw, shared_spectators.PORTS)]
    differences, native_differences, passing = [], [], []
    target = None
    for ports, nodes in sorted(groups.items()):
        src = np.array([frames[lookup[a], p, :, 0] for a, p, b, q in nodes])
        peer = np.array([frames[lookup[b], q, :, 0] for a, p, b, q in nodes])
        assert all(words[lookup[a]] == 1 << p and int(words[lookup[b]]) & (1 << q) for a, p, b, q in nodes)
        left, right = (joint(ports, src, peer, ops) for ops in instruments)
        native = joint(ports, src, peer, [np.eye(3)])
        differences.extend(.5 * abs(left - right).sum(axis=(1, 2, 3)))
        native_differences.extend(.5 * abs(left - native).sum(axis=(1, 2, 3)))
        # On a successful source ladder, transport the circular analyzer with
        # the booked real rotation. The inverse frame removes that common turn.
        passing.extend(np.column_stack([abs(src @ op.T @ circular.conj())**2 for op in (plus, minus)]))
        for i, (a, p, b, q) in enumerate(nodes):
            if a == target_id:
                assert b == target_peer and (p, q) == shared_spectators.PORTS
                index = (i, active_count, *hits)
                target = {
                    "rows": shared_spectators.ROWS, "ports": shared_spectators.PORTS,
                    "archived_negative_count_source_peer_hit_counts": [active_count, *hits],
                    "probability_for_this_same_observed_bin_plus_minus_native": [
                        float(law[index]) for law in [left, right, native]],
                }
    differences, native_differences, passing = map(np.asarray, (differences, native_differences, passing))
    expected = json.loads((roles.HERE / "singleton-roles.json").read_bytes())["marked_core_gateway"]
    assert len(differences) == expected and target is not None
    assert differences.max() < 1e-13 and native_differences.max() > 0.1
    assert passing[:, 0].mean() > .1 and passing[:, 1].max() < 1e-25
    return {
        "scope": "An applied weak ladder at one real marked source, its first eight-shot shared booking with a native real marked peer, and the two original-axis endpoint readers. Simulated laws are compared to the actual archived bin at the independently enrolled gateway.",
        "inventory_sha256": sha256(packet.read_bytes()).hexdigest(),
        "orientation_bookings": settings, "marked_peer_gateway_count": expected,
        "outcome_bins_per_gate": 81, "largest_plus_vs_minus_joint_total_variation": float(differences.max()),
        "gateways_with_native_vs_applied_ladder_total_variation_above_1e-10": int(np.sum(native_differences > 1e-10)),
        "native_vs_applied_ladder_total_variation_range_mean": [float(native_differences.min()), float(native_differences.max()), float(native_differences.mean())],
        "source_local_transported_circular_success_per_original_start_plus_minus": passing.mean(axis=0).tolist(),
        "actual_archived_booking": target,
    }


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    out = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.write:
        RESULT.write_text(out)
    else:
        print(out, end="")
