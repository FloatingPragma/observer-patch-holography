"""Test a conserved cubic face read made from two successive seam bookings."""

import argparse
from collections import defaultdict, deque
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ..archive_colour_families import measure as archive
from .centre_flux import oriented_cell
from .collective_readout import recorded_owners


OUT = Path(__file__).with_name("history-triality.json")
SWEEPS = 1_000


def measured_faces():
    faces, seams, incidence = oriented_cell()
    reports, columns = [], []
    owners = recorded_owners()
    masks = [np.frombuffer(bytes.fromhex(o["banks_hex"]), dtype=np.uint8).reshape(SWEEPS, 33)
             for o in owners]
    words = np.array([owner["sector_word"] for owner in owners])
    ids = tuple(int(owner["owner"]) for owner in owners)
    sector = (words[:, None] >> np.arange(12)) & 1
    directions = sector[:, seams[:, 1]] - sector[:, seams[:, 0]]
    draw = sim.wide_draws(202)
    verified = 0
    for j, direction in enumerate(directions.T):
        mixed_owners = np.flatnonzero(direction)
        if not len(mixed_owners):
            continue
        mixed_ids = tuple(ids[k] for k in mixed_owners)
        for sweep in range(SWEEPS):
            bank = np.packbits(draw(sweep, sim.INTERNAL, j, mixed_ids, 8) < .5, axis=1,
                               bitorder="little")[:, 0]
            np.testing.assert_array_equal(bank, [masks[k][sweep, j] for k in mixed_owners])
        verified += SWEEPS * 8 * len(mixed_owners)

    for owner, bank, direction in zip(owners, masks, directions, strict=True):
        archive.replay_owner(owner)
        for i, face in enumerate(faces):
            signs = incidence[i] * direction
            if not np.any(signs):
                continue
            into, = np.flatnonzero(signs == 1)
            out, = np.flatnonzero(signs == -1)
            column = bank[:, [into, out]].astype(int)
            columns.append(column[:-1] * 256 + column[1:])
            reports.append({"archive_row": owner["reported_row"], "ports": face.tolist(),
                            "positive_and_negative_seam": [int(into), int(out)]})
    return np.asarray(columns), reports, verified, len(owners) * SWEEPS * 24


def reduce_constraint(pivots, relation):
    """Add a homogeneous face constraint to an echelon basis over Z/3."""
    row = relation.copy() % 3
    for i, coefficient in enumerate(row):
        if row[i] == 0:
            continue
        if i in pivots:
            row[i:] = (row[i:] - row[i] * pivots[i][i:]) % 3
        else:
            pivots[i] = (int(row[i]) * row) % 3
            return True
    return False


def cycle_certificate(features, lo, hi):
    """Construct a forest of booking pairs, then sum circulation around each cycle."""
    face_count, dates, _ = features.shape
    adjacency = defaultdict(list)
    for face, block in enumerate(features):
        for date in range(lo, hi):
            a, b = (int(x) for x in block[date])
            edge = face * dates + date
            adjacency[a].append((b, edge, 1))
            adjacency[b].append((a, edge, -1))

    parent, potential = {}, {}
    cycle_count, component_count = 0, 0
    pivots, witness_cycles = {}, []
    identity = np.eye(face_count, dtype=np.int16)
    for root in adjacency:
        if root in parent:
            continue
        component_count += 1
        parent[root] = None
        potential[root] = np.zeros(face_count, dtype=np.int16)
        queue = deque([root])
        while queue:
            current = queue.popleft()
            for peer, edge, sign in adjacency[current]:
                next_value = (potential[current] + sign * identity[edge // dates]) % 3
                if peer not in parent:
                    parent[peer] = current, edge, sign
                    potential[peer] = next_value
                    queue.append(peer)
                    continue
                # Only the forward orientation checks each cycle once. Exclude tree edges.
                if sign < 0 or any(p is not None and p[1] == edge for p in (parent[current], parent[peer])):
                    continue
                cycle_count += 1
                if len(pivots) == face_count or not reduce_constraint(pivots, next_value - potential[peer]):
                    continue
                cycle = [[edge, sign]]
                for start, orientation in ((current, 1), (peer, -1)):
                    node = start
                    while parent[node] is not None:
                        node, branch_edge, branch_sign = parent[node]
                        cycle.append([branch_edge, orientation * branch_sign])
                witness_cycles.append(cycle)

    assert cycle_count == face_count * (hi - lo) - len(adjacency) + component_count
    return {"edges": face_count * (hi - lo), "observed_ordered_byte_pairs": len(adjacency),
            "components": component_count, "cycle_constraints": cycle_count,
            "face_constraint_rank_mod_3": len(pivots), "witness_cycles": witness_cycles}


def verify_cycles(features, window):
    # Independent check using only recorded edges, cancellation at booking-pair
    # indices, and elimination of the resulting small face coefficient matrix.
    dates = features.shape[1]
    coefficients = []
    for witness in window["witness_cycles"]:
        balance = defaultdict(int)
        relation = np.zeros(len(features), dtype=int)
        for edge, sign in witness:
            face, date = divmod(edge, dates)
            a, b = features[face, date]
            balance[int(a)] += sign
            balance[int(b)] -= sign
            relation[face] += sign
        assert all(value == 0 for value in balance.values())
        coefficients.append(relation)
    matrix = np.asarray(coefficients).reshape(-1, len(features)) % 3
    rank = 0
    for column in range(len(features)):
        choices = np.flatnonzero(matrix[rank:, column])
        if not choices.size:
            continue
        chosen = rank + choices[0]
        matrix[[rank, chosen]] = matrix[[chosen, rank]]
        matrix[rank] = matrix[rank] * matrix[rank, column] % 3
        matrix[rank+1:] = (matrix[rank+1:] - matrix[rank+1:, column, None] * matrix[rank]) % 3
        rank += 1
    assert rank == len(coefficients) == window["face_constraint_rank_mod_3"]


def fixed_link_control():
    faces, _, incidence = oriented_cell()
    # Supply a persistent shared ternary record at a single seam. The two
    # observers of adjacent faces read the same record with opposite signs.
    link = np.zeros(30, dtype=int)
    link[0] = 1
    flux = (incidence @ link) % 3
    reverse = (incidence @ -link) % 3
    assert tuple(sorted(flux[flux != 0])) == (1, 2)
    np.testing.assert_array_equal(flux, -reverse % 3)
    return [{"ports": face.tolist(), "forward_and_reverse": [int(a), int(b)]}
            for face, a, b in zip(faces, flux, reverse, strict=True) if a]


def run():
    features, labels, bits, terminal = measured_faces()
    windows = {}
    for name, lo, hi in (("first_500", 0, 499), ("last_500", 500, 999), ("all_1000", 0, 999)):
        record = cycle_certificate(features, lo, hi)
        verify_cycles(features, record)
        windows[name] = record
    assert windows["all_1000"]["face_constraint_rank_mod_3"] == len(labels)
    independent_faces = []
    for i in range(len(labels)):
        one_face = features[i:i+1]
        record = cycle_certificate(one_face, 0, SWEEPS - 1)
        verify_cycles(one_face, record)
        if record["face_constraint_rank_mod_3"]:
            independent_faces.append(i)
    return {"archive_excerpt_sha256": sha256(archive.RECEIPT.read_bytes()).hexdigest(),
            "unlike_sign_bits_verified": bits, "terminal_bits_verified": terminal,
            "face_order": labels, "edge_index_key": "face index * 999 + second sweep (one-based) - 2",
            "windows": windows, "face_indices_individually_forced_to_zero": independent_faces,
            "supplied_persistent_link_control": fixed_link_control()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(OUT.read_text()):
        raise SystemExit("Two-booking triality differs from the saved cycle certificate")
    print({key: row["face_constraint_rank_mod_3"] for key, row in result["windows"].items()})
