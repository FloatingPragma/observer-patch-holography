"""Classify recorded twelve-port contrasts in the calibrated collective-current basis."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from .collective_port_current import address_response
from .lepton_search.shortlist_held_arrivals import get_topology

HERE = Path(__file__).parent
RESULT = HERE / "family-assignment-screen.json"
NAMES = ("zero", "uniform", "colour_quadrupole", "paired_colour_and_weak_rotations", "mixed")
PORTS = np.arange(12)


def bit_columns(words):
    return ((words[:, None] >> PORTS) & 1).astype(np.int8)


def families(records, pairs):
    """The common port weight is recorded separately from the angular response."""
    left, right = records[:, pairs[:, 0]], records[:, pairs[:, 1]]
    pair_sum = left + right
    odd = np.any(left != right, axis=1)
    even = np.any(pair_sum != pair_sum[:, :1], axis=1)
    kinds = np.where(odd, np.where(even, 4, 3), np.where(even, 2, np.any(records != 0, axis=1)))
    return kinds, pair_sum


def verify_chart():
    axes, conjugate = law.port_vectors()
    pairs = np.array(
        [(p, q) for p in range(12) for q in range(p + 1, 12) if np.all(axes[p] == -axes[q])]
    )
    assert pairs.shape == (6, 2)
    odd, _, projectors, _ = address_response()
    assert np.linalg.matrix_rank(np.column_stack((axes, conjugate))[pairs[:, 0]]) == 6
    np.testing.assert_allclose(odd[pairs[:, 0]], -odd[pairs[:, 1]], atol=1e-13, rtol=0)
    np.testing.assert_allclose(projectors[pairs[:, 0]], projectors[pairs[:, 1]], atol=1e-13, rtol=0)
    pure = projectors[pairs[:, 0]].reshape(6, 9)
    np.testing.assert_allclose(pure @ pure.T, 0.8 * np.eye(6) + 0.2, atol=1e-13, rtol=0)

    # Integer comparison records make the two odd sums Galois conjugates.
    # Enumerate all allowed pair differences (-2..2) as an independent check.
    differences = np.indices((5,) * 6).reshape(6, -1).T - 2
    for block in (odd[:, :3, :3], odd[:, 3:, 3:]):
        response = differences @ block[pairs[:, 0]].reshape(6, 9)
        np.testing.assert_array_equal(
            np.max(abs(response), axis=1) < 1e-12, np.all(differences == 0, axis=1)
        )
    return pairs


def pinned_words(path, digest, owners, readers):
    with path.open("rb") as stream:
        h = sha256()
        while block := stream.read(2**20):
            h.update(block)
    if h.hexdigest() != digest or path.stat().st_size != 2 * owners * readers:
        raise ValueError(f"Archived block fails the versioned digest or size check: {path}")
    shape = (owners,) if readers == 1 else (owners, readers)
    return np.memmap(path, dtype="<u2", mode="r", shape=shape)


def linked_candidates(rows, topology_path, owners):
    enrollment = json.loads((HERE / "lepton_search/archive-enrollment.json").read_text())
    topology = get_topology(topology_path, enrollment["topology_digest"])
    run = json.loads((HERE / "aws_1000_sweep_run.json").read_text())
    core = np.flatnonzero(topology.distance <= run["summary"]["radius"])
    assert len(core) == owners
    nodes = core[rows]
    neighbors = topology.neighbors[nodes]
    assert np.all(neighbors >= 0)
    matched = np.isin(neighbors, nodes)
    other_rows = np.searchsorted(core, neighbors)
    within_core = (other_rows < len(core)) & (core[np.minimum(other_rows, len(core) - 1)] == neighbors)
    edges = [
        [row, int(peer)]
        for row, peers, mask in zip(rows, other_rows, matched, strict=True)
        for peer in peers[mask]
        if row < peer
    ]
    assert 2 * len(edges) == matched.sum()
    return {
        "topology_digest": enrollment["topology_digest"],
        "both_reader_rows": rows,
        "neighbor_endpoints_inside_core": int(within_core.sum()),
        "adjacent_pairs_of_nominations": edges,
    }


def screen(paths, topology):
    census = json.loads((HERE / "protected-shapes.json").read_text())
    owners = census["core_owners"]
    sector = pinned_words(paths[0], census["words_sha256"], owners, 1)
    before, after = [
        pinned_words(path, census["click_sweep_sha256"][sweep], owners, 2)
        for path, sweep in zip(paths[1:], ("1", "1000"), strict=True)
    ]
    pairs = verify_chart()
    protected = np.zeros(5, dtype=np.int64)
    by_reader = np.zeros((5, 5), dtype=np.int64)
    templates = families(bit_columns(np.arange(4096)), pairs)[0]
    shape_groups = {s["word"]: NAMES[templates[int(s["word"][::-1], 2)]] for s in census["shapes"]}
    examples = {}
    both_colour, identical_colour = [], []
    hold_sum, hold_count = 0.0, 0
    word_population = np.bincount(sector, minlength=4096)
    selected_by_word = np.zeros(4096, dtype=np.int64)
    colour_b_by_word = np.zeros(4096, dtype=np.int64)
    both_by_word = np.zeros(4096, dtype=np.int64)
    weights_by_word = np.zeros((4096, 6))
    b_sums_by_word = np.zeros((4096, 6))
    observed_by_word = np.zeros(4096)
    for start in range(0, owners, 2**16):
        span = slice(start, min(start + 2**16, owners))
        protected += np.bincount(templates[sector[span]], minlength=5)
        deltas = [bit_columns(after[span, i]) - bit_columns(before[span, i]) for i in range(2)]
        kind_a, sums_a = families(deltas[0], pairs)
        kind_b, sums_b = families(deltas[1], pairs)
        by_reader += np.bincount(5 * kind_a + kind_b, minlength=25).reshape(5, 5)
        select = kind_a == 2
        words = sector[span]
        selected_by_word += np.bincount(words[select], minlength=4096)
        colour_b_by_word += np.bincount(words[kind_b == 2], minlength=4096)
        both_by_word += np.bincount(words[select & (kind_b == 2)], minlength=4096)
        for j in range(6):
            b_sums_by_word[:, j] += np.bincount(words, weights=sums_b[:, j], minlength=4096)
        if select.any():
            # Select sites/directions using A alone. Allocate signed weights to
            # both members of each antipodal pair, removing the trace offset.
            response = sums_a[select].astype(float)
            response -= response.mean(axis=1, keepdims=True)
            response /= 2 * np.abs(response).sum(axis=1, keepdims=True)
            signed = np.sum(response * sums_b[select], axis=1)
            hold_sum += signed.sum()
            hold_count += len(signed)
            observed_by_word += np.bincount(words[select], weights=signed, minlength=4096)
            for j in range(6):
                weights_by_word[:, j] += np.bincount(
                    words[select], weights=response[:, j], minlength=4096
                )
        same = np.all(deltas[0] == deltas[1], axis=1)
        both = select & (kind_b == 2)
        both_colour.extend((start + np.flatnonzero(both)).tolist())
        identical_colour.extend((start + np.flatnonzero(both & same)).tolist())
        for k, name in enumerate(NAMES):
            if name in examples:
                continue
            matches = np.flatnonzero(same & (kind_a == k))
            if len(matches):
                local = int(matches[0])
                row = start + local
                examples[name] = {
                    "row": row,
                    "sector_word": int(sector[row]),
                    "sweep_1_words_A_B": before[row].tolist(),
                    "sweep_1000_words_A_B": after[row].tolist(),
                    "agreed_signed_port_change": deltas[0][local].tolist(),
                }
    assert protected.sum() == by_reader.sum() == owners
    assert hold_count == by_reader[2].sum()
    # Exact mean over all OTHER owners with the identical protected word.
    # This holds fixed the twelve sector labels, reader, dates and port chart.
    assert np.min(word_population) > 1
    different_owner_sum = np.einsum("wi,wi->w", weights_by_word, b_sums_by_word) - observed_by_word
    cross_owner_mean = np.sum(different_owner_sum / (word_population - 1)) / hold_count
    cross_owner_agreements = np.sum(
        (selected_by_word * colour_b_by_word - both_by_word) / (word_population - 1)
    )
    for i, name in enumerate(NAMES):
        assert protected[i] == sum(
            s["owners"] for s in census["shapes"] if shape_groups[s["word"]] == name
        )
    return {
        "source": census["source"],
        "etag": census["etag"],
        "words_sha256": census["words_sha256"],
        "click_sweep_sha256": census["click_sweep_sha256"],
        "owners": owners,
        "categories": list(NAMES),
        "antipodal_ports": pairs.tolist(),
        "number_of_addressed_masks_by_category": np.bincount(templates, minlength=5).tolist(),
        "protected_shapes_by_category": [sum(v == k for v in shape_groups.values()) for k in NAMES],
        "protected_owners_by_category": protected.tolist(),
        "sweep_change_cross_table_rows_A_columns_B": by_reader.tolist(),
        "first_agreed_change_examples": examples,
        "colour_quadrupole_nominations": {
            **linked_candidates(both_colour, topology, owners),
            "identical_signed_changes_on_both_readers": identical_colour,
        },
        "reader_B_traceless_contrast_at_reader_A_colour_quadrupole_candidates": {
            "owners": hold_count,
            "mean_signed_change": round(hold_sum / hold_count, 7),
            "conditional_99_half_width": round(sqrt(2 * log(200) / hold_count), 7),
            "other_owner_same_sector_word_mean_signed_change": round(float(cross_owner_mean), 7),
            "other_owner_same_sector_word_expected_family_agreements": round(
                float(cross_owner_agreements), 4
            ),
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--files", required=True, type=Path, nargs=3, metavar=("WORDS", "CLICKS_1", "CLICKS_1000")
    )
    parser.add_argument("--topology", required=True, type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = screen(args.files, args.topology)
    if args.write:
        RESULT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    elif data != json.loads(RESULT.read_bytes()):
        raise ValueError("Family assignment screen differs from the deposited result")
    print(json.dumps(data, indent=2))
