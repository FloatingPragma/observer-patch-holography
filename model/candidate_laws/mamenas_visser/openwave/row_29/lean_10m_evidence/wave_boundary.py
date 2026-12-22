"""Test a free nearest-neighbor wave on the complete support of passive owner records."""

import argparse
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...row_11.large_slice.sector_scan.__main__ import read_inputs
from ...row_22.archive_colour_families import measure as archive
from . import shared_polarimeter


def other_neighbors(top, owners, parent):
    neighbors = top.neighbors[owners]
    slots = np.argwhere(neighbors != parent[:, None])[:, 1].reshape(-1, 2)
    selected = neighbors[np.arange(len(owners))[:, None], slots]
    np.testing.assert_array_equal((neighbors == parent[:, None]).sum(axis=1), 1)
    if np.any(selected < 0):
        raise ValueError("Incomplete neighborhood")
    back = top.reverse_slots[owners[:, None], slots]
    np.testing.assert_array_equal(top.neighbors[selected, back], np.broadcast_to(owners[:, None], selected.shape))
    return selected


def active_peer(top, owners, antipodes):
    n = top.neighbors[owners]
    if np.any(n < 0):
        raise ValueError("Missing gateway")
    back = top.reverse_slots[owners]
    np.testing.assert_array_equal(top.neighbors[n, back], np.broadcast_to(owners[:, None], n.shape))
    active = antipodes[top.ports[owners]] != top.ports[n, back]
    np.testing.assert_array_equal(active.sum(axis=1), 1)
    return n[np.arange(len(owners)), np.argmax(active, axis=1)]


def boundaries(top, owners, mates):
    # Both endpoints and their neighbors may read the changed launch.
    leaves = np.column_stack((other_neighbors(top, owners, mates), other_neighbors(top, mates, owners)))
    support = np.column_stack((owners, mates, leaves))
    np.testing.assert_array_equal(np.min(np.diff(np.sort(support, axis=1), axis=1), axis=1) > 0, True)
    outer = np.stack([other_neighbors(top, leaves[:, j], owners if j < 2 else mates)
                      for j in range(4)], axis=1)
    outward = outer.reshape(-1, 8)
    exterior = ~(outward[:, :, None] == support[:, None, :]).any(axis=2)
    # An exterior vertex appears once iff just one edge enters the support.
    unique = (outward[:, :, None] == outward[:, None, :]).sum(axis=2) == 1
    witnesses = (exterior & unique).reshape(-1, 4, 2).sum(axis=2)
    return witnesses


def census(top, radius, antipodes):
    counts = np.zeros(3, dtype=np.int64)
    passed, total = 0, 0
    for start in range(0, len(top.distance), 65536):
        rows = np.flatnonzero(top.distance[start:start+65536] <= radius) + start
        if not len(rows):
            continue
        mates = active_peer(top, rows, antipodes)
        np.testing.assert_array_equal(active_peer(top, mates, antipodes), rows)
        witnesses = boundaries(top, rows, mates)
        counts += np.bincount(witnesses.ravel(), minlength=3)
        passed += int(np.all(witnesses > 0, axis=1).sum())
        total += len(rows)
    return {"core_sources": total, "complete_two_round_boundary_certificates": passed,
            "leaf_occurrences_by_0_1_2_exclusive_neighbors": counts.tolist()}


def center_test(top, words, radius, opposite):
    core = np.flatnonzero(top.distance <= radius)
    center, = np.flatnonzero(top.distance == 0)
    peer = active_peer(top, np.array([center]), opposite)[0]
    slot, = np.flatnonzero(top.neighbors[center] == peer)
    port, far = top.ports[center,slot], top.ports[peer,top.reverse_slots[center,slot]]
    assert (words[center] >> port) & 1 != (words[peer] >> far) & 1
    run = shared_polarimeter.run()
    receiver_row, = [l["receiver_row"] for l in run["gateways"] if l["source_port"] == 3]
    receiver = core[receiver_row]
    shell = top.neighbors[center]
    witnesses = top.neighbors[receiver][top.neighbors[receiver] != center]
    assert receiver in shell and top.distance[witnesses].tolist() == [2,2]
    np.testing.assert_array_equal(np.isin(top.neighbors[witnesses], [center,*shell]).sum(axis=1), 1)
    # For the normalized graph equation q(t+1) = 2q(t)-q(t-1)+(P-I)q(t):
    # q(0)=q(1)=delta_center; at t=2 it moves to P delta, and at t=3
    # each exclusive two-hop witness receives 1/9. Check the integer numerators.
    ring1_numerator = (top.neighbors[top.neighbors[witnesses]] == center).sum(axis=2)
    np.testing.assert_array_equal(ring1_numerator.sum(axis=1), [1, 1])
    n = 998 * 8
    error = sqrt(log(2/.01)/(2*n))  # one-sided, simultaneous for two launch changes
    contrasts = []
    for launch in run["port_3_controlled_relaunches"][1:]:
        changes = launch["interior_shared_bits_changed_at_port_3_vs_X"]
        lower = changes / n - error
        assert lower > 0
        contrasts.append({"launch_axis":launch["launch_axis"],"changed_bits_in_sweeps_2_to_999":changes,
                          "original_and_relaunch_comparisons":n,"mean_absolute_gap_99_lower":lower,
                          "normalized_laplacian_residual_99_lower_at_each_witness":lower/3})
    return {"center_row":run["center_row"], "signal_receiver_row":receiver_row,
            "exclusive_witness_rows":np.searchsorted(core,witnesses).tolist(),
            "forced_launch_support_rows":np.searchsorted(core, [center,*shell]).tolist(),
            "normalized_graph_impulse_at_each_witness_tick_three":"1/9",
            "launch_controls":contrasts}


def run(topology_path, words_path):
    summary = json.loads(archive.RUN.read_bytes())["summary"]
    top, words, _ = read_inputs(topology_path, words_path, summary)
    axes = law.port_vectors()[0]
    matches = np.all(axes[:, None] == -axes[None, :], axis=2)
    np.testing.assert_array_equal(matches.sum(axis=1), 1)
    opposite = np.argmax(matches, axis=1)
    result = census(top, summary["radius"], opposite)
    assert result["complete_two_round_boundary_certificates"] == summary["core_owners"]
    result["center"] = center_test(top, words, summary["radius"], opposite)
    result["topology_digest"] = summary["topology_digest"]
    result["sector_word_sha256"] = summary["records_sha256"]["words"]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("topology", type=Path)
    parser.add_argument("words", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.topology,args.words), indent=2, allow_nan=False))

