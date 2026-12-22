"""Compare a sharp triplet ray and its centre-neutral polarization tensor on 10M bookings."""

import argparse
from hashlib import sha256
import json
from math import comb
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ...row_11.large_slice.family_assignment_screen import HERE, pinned_words
from ...row_11.large_slice.lepton_search.shortlist_held_arrivals import get_topology
from .retained_colour_bypass import run as retained_bypass

RESULT = Path(__file__).with_name("colour-identity-readout.json")


def cohort(topology_path, paths):
    receipt = json.loads((HERE / "family-assignment-screen.json").read_bytes())
    screen = receipt["colour_quadrupole_nominations"]
    topo = get_topology(topology_path, screen["topology_digest"])
    core = np.flatnonzero(topo.distance <= 2582)
    word = pinned_words(paths[0], receipt["words_sha256"], len(core), 1)
    clicks = {
        sweep: pinned_words(path, receipt["click_sweep_sha256"][str(sweep)], len(core), 2)
        for sweep, path in zip((1, 1000), paths[1:], strict=True)
    }
    axes = law.port_vectors()[0]

    def active(node):
        gateways = []
        for slot, peer in enumerate(topo.neighbors[node]):
            back = int(topo.reverse_slots[node, slot])
            p, q = int(topo.ports[node, slot]), int(topo.ports[peer, back])
            if np.any(axes[p] + axes[q]):
                gateways.append((int(peer), slot, p, q))
            else:
                for count in range(9):
                    np.testing.assert_allclose(sim.rotation(p, q, count), np.eye(6), atol=1e-14)
        (link,) = gateways
        return link

    links = {}
    for row in screen["identical_signed_changes_on_both_readers"]:
        node = int(core[row])
        other, _, _, _ = active(node)
        low, high = sorted((node, other))
        dest, slot, p, q = active(low)
        back, _, qp, pp = active(high)
        assert (dest, back, qp, pp) == (high, low, q, p)
        links[low, high] = (slot, p, q)

    nodes = np.array(list(links)).reshape(-1)
    assert len(set(nodes)) == len(nodes)
    rows = np.searchsorted(core, nodes)
    np.testing.assert_array_equal(core[rows], nodes)
    addresses = tuple(int(topo.meta["address_base"]) + int(topo.address_suffixes[i].view(">u4").item()) for i in nodes)
    np.testing.assert_array_equal(sim.source_words(202, addresses, "native"), word[rows])
    provenance = {
        "enrollment_sha256": sha256((HERE / "family-assignment-screen.json").read_bytes()).hexdigest(),
        "topology_digest": screen["topology_digest"],
        "word_sha256": receipt["words_sha256"],
        "reader_words_sha256": receipt["click_sweep_sha256"],
        "nominated_owners": len(screen["identical_signed_changes_on_both_readers"]),
        "unique_active_links": len(links),
    }
    nominees = np.isin(rows, screen["identical_signed_changes_on_both_readers"])
    return addresses, word[rows], rows, nominees, np.array(list(links.values())).T, clicks, provenance


def rotation_bank(p, q):
    matrices = np.array([sim.rotation(int(p), int(q), n) for n in range(9)])
    np.testing.assert_allclose(matrices.imag, 0, atol=1e-15)
    np.testing.assert_allclose(matrices[:, :3, 3:], 0, atol=1e-15)
    np.testing.assert_allclose(matrices[:, 3:, :3], 0, atol=1e-15)
    return np.stack((matrices[:, :3, :3].real, matrices[:, 3:, 3:].real), axis=1)


def run(topology_path, paths):
    addresses, words, rows, nominees, (slots, ports, peer_ports), clicks, provenance = cohort(topology_path, paths)
    owners = len(rows)
    flags = ((words[:, None] >> np.arange(12)) & 1).astype(np.int8)
    left, right = np.arange(0, owners, 2), np.arange(1, owners, 2)
    draw = sim.wide_draws(202)
    internal = np.array([rotation_bank(*edge) for edge in law.LABELLING])
    external = np.array([rotation_bank(p, q) for p, q in zip(ports, peer_ports, strict=True)])
    link_ix = np.arange(len(slots))
    np.testing.assert_array_equal(nominees[left] + nominees[right].astype(int), 1)
    source = np.where(nominees[left], left, right)
    peer = np.where(nominees[left], right, left)
    source_port = np.where(nominees[left], ports, peer_ports)
    peer_port = np.where(nominees[left], peer_ports, ports)
    peer_banks = external[link_ix[:, None], np.arange(9)[None, :], flags[peer, peer_port, None]]
    fair_weights = np.array([comb(8, n) / 256 for n in range(9)])
    contrast_squared = np.zeros((2, len(slots)))
    # Independent updates. Q = vv^dagger - I/3 belongs to the adjoint under
    # colour conjugation. The orbit has fixed norm; it is not a free octet particle.
    ray = np.zeros((owners, 12, 3))
    ray[..., 0] = 1
    tensor = np.tile(np.diag([2/3, -1/3, -1/3]), (owners, 12, 1, 1))

    largest_bank_difference = 0.
    largest_read_difference = 0.
    sector_hist = np.zeros((2, 2), dtype=int)
    np.add.at(sector_hist, (flags[left, ports], flags[right, peer_ports]), 1)
    archived_matches = 0
    signs = 0
    clicks_compared = 0

    def book(a, b, qa, qb, same, draws):
        nonlocal largest_bank_difference, signs
        overlap_ray = np.einsum("bi,bi->b", a, b)**2
        overlap_tensor = 1/3 + np.einsum("bij,bij->b", qa, qb)
        p = np.clip((1-same*overlap_ray)/2, 0, 1)
        q = np.clip((1-same*overlap_tensor)/2, 0, 1)
        largest_bank_difference = max(largest_bank_difference, float(np.max(abs(p-q))))
        mask, test_mask = draws < p[:, None], draws < q[:, None]
        np.testing.assert_array_equal(mask, test_mask)
        signs += mask.size
        return mask.sum(axis=1)

    def turn(ix, port, rotation):
        ray[ix, port] = (rotation @ ray[ix, port, :, None])[..., 0]
        tensor[ix, port] = rotation @ tensor[ix, port] @ rotation.transpose(0, 2, 1)

    for t in range(1000):
        order = range(30) if t % 2 == 0 else range(29, -1, -1)
        for edge in order:
            a, b = law.LABELLING[edge]
            count = book(ray[:, a], ray[:, b], tensor[:, a], tensor[:, b], flags[:, a]==flags[:, b],
                         draw(t, sim.INTERNAL, edge, addresses, 8))
            for port in (a, b):
                turn(slice(None), port, internal[edge, count, flags[:, port]])
        draws = np.empty((len(slots), 8))
        for slot in np.unique(slots):
            inside = slots == slot
            selected = tuple(addresses[i] for i in left[inside])
            draws[inside] = draw(t, sim.EXTERNAL, int(slot), selected, 8)
        same = flags[left, ports] == flags[right, peer_ports]
        # Replay the receiving history up to this appointment. Change only
        # the launch polarization, parallel / perpendicular to the arriving
        # peer. Its eight signed comparisons can change the receiver's turn.
        # Opposite sharp sector tags keep this bank fair under either launch.
        turned_peer = (peer_banks @ ray[peer, peer_port, None, :, None])[..., 0]
        rates = 1 - turned_peer[:, :, 0]**2
        contrast = same * ((rates @ fair_weights) - rates[:, 0])
        contrast_squared[t//500] += contrast**2
        count = book(ray[left, ports], ray[right, peer_ports], tensor[left, ports], tensor[right, peer_ports],
                     same, draws)
        for ix, port in ((left, ports), (right, peer_ports)):
            turn(ix, port, external[link_ix, count, flags[ix, port]])
        pred_ray = 1-ray[..., 0]**2
        pred_tensor = 2/3-tensor[..., 0, 0]
        largest_read_difference = max(largest_read_difference, float(np.max(abs(pred_ray-pred_tensor))))
        ur = draw(t, sim.READER, 0, addresses, 24).reshape(owners, 2, 12)
        recorded = ur < pred_ray[:, None, :]
        np.testing.assert_array_equal(recorded, ur < pred_tensor[:, None, :])
        clicks_compared += recorded.size
        if t + 1 in clicks:
            np.testing.assert_array_equal(recorded @ (1 << np.arange(12)), clicks[t+1][rows])
            archived_matches += recorded.size

    # With a coherent bypass, the two relative centre quadratures separate
    # triality 0,+1,-1. The launch must share the unaffected bypass coherence;
    # adding a fresh detector would contribute calibration, not an archived click.
    omega = np.exp(2j*np.pi/3)
    arms = {str(triality): [round(abs(1 + phase * omega**triality)**2/4, 9) for phase in (1, 1j)]
            for triality in (0, 1, -1)}
    assert largest_bank_difference < 1e-10 and largest_read_difference < 1e-10
    rms = np.sqrt(contrast_squared / 500)
    clear = np.flatnonzero((flags[source, source_port] == 0) & (flags[peer, peer_port] == 0))
    i = clear[rms[0, clear].argmax()]
    assert len(clear) == 21
    return {
        **provenance,
        "owners_replayed": owners,
        "distinct_active_links_by_low_high_sector": sector_hist.tolist(),
        "sweeps": 1000,
        "replayed_internal_and_active_link_comparison_signs": signs,
        "replayed_two_station_terminal_bits": clicks_compared,
        "original_click_bits_checked_at_sweeps_1_and_1000": archived_matches,
        "different_replayed_signs_or_clicks": 0,
        "upper_bound_numerical_difference_each_conditional_probability": 1e-10,
        "rebooked_source_sensitivity": {
            "scope": "Counterfactual receiver probability with the enrolled donor aligned or orthogonal to its actual arriving peer, marginalized over the fresh eight-sign bank. RMS over each half of the original appointment histories; shortlist was selected retrospectively.",
            "links_with_nonzero_rms_both_windows": int(np.count_nonzero(np.all(rms > 1e-12, axis=0))),
            "opposite_sector_links_with_zero_rms_both_windows": int(np.count_nonzero(~same & np.all(rms == 0, axis=0))),
            "clear_links_ranked": len(clear),
            "largest_first_window_clear_link": {
                "donor_row_port": [int(rows[source[i]]), int(source_port[i])],
                "receiver_row_port": [int(rows[peer[i]]), int(peer_port[i])],
                "rms_click_probability_changes_sweeps_1_500_and_501_1000": np.round(rms[:, i], 9).tolist(),
                "frozen_bank_contrast": 0,
            },
        },
        "reference_arm_predictions_cosine_quadrature_by_triality": arms,
        "strongest_clear_link_controlled_bypass_sweep_1000": retained_bypass(ray[peer[i], peer_port[i]]),
        "scope": "Sharp-sector product formation. Reconstructed intermediate records are distinguished from the two original archived detector epochs. The equivalent adjoint tensor is a polarization observable of the ray, not evidence for a gluon particle.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--topology", required=True, type=Path)
    parser.add_argument("--files", required=True, nargs=3, type=Path, metavar=("WORDS", "SWEEP1", "SWEEP1000"))
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.topology, args.files)
    if args.write:
        RESULT.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    elif json.loads(RESULT.read_bytes()) != result:
        raise ValueError("Colour identity replay differs from its receipt")
    print(json.dumps(result, indent=2))

