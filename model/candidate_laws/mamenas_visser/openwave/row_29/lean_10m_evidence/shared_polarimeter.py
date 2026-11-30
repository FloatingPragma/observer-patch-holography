"""Read the center's launch polarization through two passive shared 10M gateways."""

import gzip
import json
from math import log, sqrt

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ...row_22.archive_colour_families import measure as archive


def symmetric_basis():
    basis = [np.diag([1., -1., 0.]) / sqrt(2), np.diag([1., 1., -2.]) / sqrt(6)]
    for a, b in ((0, 1), (0, 2), (1, 2)):
        elem = np.zeros((3, 3))
        elem[a, b] = elem[b, a] = 1 / sqrt(2)
        basis.append(elem)
    return np.stack(basis)


def trace_design(axes):
    return np.einsum("ti,kij,tj->tk", axes, symmetric_basis(), axes)


def booked_words(owner):
    return np.frombuffer(bytes.fromhex(owner["banks_hex"]), dtype="u1").reshape(1000, 33)


def reciprocal(center, slot, peers):
    port, pair = center["gateways"][slot]
    byte = booked_words(center)[:, 30 + slot]
    matched = []
    for peer in peers:
        for back, (q, other_pair) in enumerate(peer["gateways"]):
            if pair == other_pair and port != q and np.array_equal(byte, booked_words(peer)[:, 30 + back]):
                matched.append((peer, q, back))
    if len(matched) != 1:
        raise ValueError("Shared sequence and port chart must select exactly one peer")
    return matched[0]


def port_frames(owner, port):
    """Local frame at the gateway, after that date's complete internal pass."""
    signs = booked_words(owner)
    slot, = (s for s, (p, _) in enumerate(owner["gateways"]) if p == port)
    pair = owner["gateways"][slot][1]
    block = 3 * ((owner["sector_word"] >> port) & 1)
    view = slice(block, block + 3)

    def rotate(edge, mask):
        return sim.rotation(*edge, int(mask).bit_count())[view, view].real

    for k in range(9):
        np.testing.assert_allclose(sim.rotation(*pair, k), np.eye(6), atol=1e-14)

    frame = np.eye(3)
    history = []
    seams = [i for i, edge in enumerate(law.LABELLING) if port in edge]
    for t, posts in enumerate(signs):
        for seam in seams[::1 if t % 2 == 0 else -1]:
            frame = rotate(law.LABELLING[seam], posts[seam]) @ frame
        history.append(frame)
    return np.asarray(history)


def read_axis(axes, counts):
    """Trace-one least squares on the first 500 dates, frozen for the next 500."""
    basis = symmetric_basis()
    design = trace_design(axes[:500])
    held_axes = axes[500:]
    train = 1 - counts[:500] / 4
    held = 1 - counts[500:] / 4
    extractor = np.linalg.pinv(design)
    estimate = np.eye(3)/3 + np.einsum("k,kij->ij", extractor @ (train-1/3), basis)
    _, vectors = np.linalg.eigh(estimate)
    inferred = vectors[:, -1]
    prediction = (held_axes @ inferred)**2
    win = np.mean((held-1/3)**2 - (held-prediction)**2)
    # Two links times two statistical conclusions. Per-shot squared-error
    # improvement is affine in the signed (+1/-1) observation.
    n = len(held)
    win_radius = sqrt(log(8/.01) * np.sum((prediction - 1/3)**2) / n**2)
    # Archive's registered launch is disclosed only here for validation.
    x_weights = basis[:, 0, 0] @ extractor
    fidelity_radius = sqrt(log(8/.01) * 2 * np.sum(x_weights**2) / 8)
    tangent = held_axes[:, :1] * held_axes[:, 1:]  # derivative of minus-sign p at X
    np.testing.assert_allclose(np.einsum("ti,ti->t", axes, axes), 1, atol=1e-10)
    return {
        "training_design_singular_values": np.linalg.svd(design, compute_uv=False).tolist(),
        "held_design_singular_values": np.linalg.svd(trace_design(held_axes), compute_uv=False).tolist(),
        "minimum_rms_derivative_for_any_unit_tangent_at_X":
            float(np.linalg.svd(tangent, compute_uv=False)[-1] / sqrt(n)),
        "train_estimated_symmetric_trace_one_matrix": estimate.tolist(),
        "blind_axis_abs_coordinates": np.abs(inferred).tolist(),
        "blind_axis_angle_from_registered_X_deg":
            float(np.degrees(np.arccos(np.clip(abs(inferred[0]), 0, 1)))),
        "registered_X_fidelity_from_train": float(estimate[0, 0]),
        "registered_X_fidelity_99_radius": fidelity_radius,
        "held_squared_error_improvement_over_isotropic": float(win),
        "held_improvement_99_radius": win_radius,
    }


def relaunch(center, passives):
    """Rebook all center comparisons after changing only the port-3 launch."""
    ports = 12
    word = center["sector_word"]
    marks = (word >> np.arange(ports)) & 1
    archived = booked_words(center)
    clicks = np.frombuffer(bytes.fromhex(center["clicks_hex"]), dtype="<u2").reshape(1000, 2)
    draw = sim.wide_draws(202)
    owner = (int(center["owner"]),)
    inside = np.array([[draw(t, sim.INTERNAL, seam, owner, 8)[0] for seam in range(30)]
                       for t in range(1000)])
    terminal = np.array([draw(t, sim.READER, 0, owner, 24)[0].reshape(2, 12) for t in range(1000)])
    # Center's sole active gateway is mixed-sector. Its original fair draw
    # can be coupled unchanged for any orbital launch of the same sector.
    mixed_slot, = [s for s in range(3) if s not in passives]
    mixed_port, mixed_pair = center["gateways"][mixed_slot]
    assert mixed_port == 10 and marks[mixed_port] == 1
    launch_port = 3
    changed_signs = []
    for label in range(3):
        stock = np.repeat(np.eye(3)[0:1], ports, axis=0)
        stock[launch_port] = np.eye(3)[label]
        frame = np.eye(3)
        recorded_axes = []
        public = np.zeros_like(archived)
        for t in range(1000):
            for seam in (range(30) if t % 2 == 0 else range(29, -1, -1)):
                p, q = law.LABELLING[seam]
                overlap = np.dot(stock[p], stock[q]) if marks[p] == marks[q] else 0.
                offered = inside[t, seam] < (1-overlap**2)/2
                public[t, seam] = np.packbits(offered, bitorder="little")[0]
                full = sim.rotation(p, q, int(offered.sum())).real
                for site in (p, q):
                    offset = 3*marks[site]
                    block = full[offset:offset+3, offset:offset+3]
                    stock[site] = block @ stock[site]
                    if site == launch_port:
                        frame = block @ frame
            for slot, (port, peer_stock, uniforms) in passives.items():
                offered = uniforms[t] < (1 - float(stock[port] @ peer_stock[t])**2)/2
                public[t, 30+slot] = np.packbits(offered, bitorder="little")[0]
                if port == launch_port:
                    recorded_axes.append(frame.T @ peer_stock[t])
            public[t, 30+mixed_slot] = archived[t, 30+mixed_slot]
            k = int(public[t, 30+mixed_slot]).bit_count()
            stock[mixed_port] = sim.rotation(*mixed_pair, k)[3:, 3:].real @ stock[mixed_port]
            if label == 0:
                read = (terminal[t] < (1-stock[:,0]**2)) @ (1 << np.arange(ports))
                np.testing.assert_array_equal(read, clicks[t])
        if label == 0:
            np.testing.assert_array_equal(public, archived)
        axes = np.array(recorded_axes)
        slot, = [s for s, (p, _, _) in passives.items() if p == launch_port]
        bytes_ = public[:, 30+slot]
        overlap = np.array([1 - int(b).bit_count()/4 for b in bytes_])
        estimate = np.eye(3)/3 + np.einsum("k,kij->ij",
                    np.linalg.lstsq(trace_design(axes[:500]), overlap[:500]-1/3, rcond=None)[0], symmetric_basis())
        axis = np.linalg.eigh(estimate)[1][:,-1]
        held = ((axes[500:] @ axis)**2 - overlap[500:])**2
        changed_signs.append({
            "launch_axis": label, "blind_nearest_axis": int(np.argmax(abs(axis))),
            "blind_axis_error_deg": float(np.degrees(np.arccos(abs(axis[label])))),
            "held_squared_error_improvement_over_isotropic": float(np.mean((overlap[500:]-1/3)**2 - held)),
            "distinct_native_shared_bits_changed_at_port_3_vs_X":
                sum(int(b).bit_count() for b in bytes_ ^ archived[:,30+slot]),
            "interior_shared_bits_changed_at_port_3_vs_X":
                sum(int(b).bit_count() for b in bytes_[1:-1] ^ archived[1:-1,30+slot]),
        })
        assert int(np.argmax(abs(axis))) == label
    return changed_signs


def run():
    data = json.loads(gzip.decompress(archive.RECEIPT.read_bytes()))
    run_meta = json.loads(archive.RUN.read_bytes())
    archive.verify_excerpt(data["excerpts"], run_meta["archive"], data["source"])
    center, *peers = data["excerpts"]
    recorded = []
    passives = {}
    xyz, _ = law.port_vectors()
    draw = sim.wide_draws(202)
    for pair in (*law.LABELLING, *(pair for _, pair in center["gateways"])):
        for k in range(9):
            turn = sim.rotation(*pair, k)
            np.testing.assert_array_equal(turn.imag, 0)
            np.testing.assert_array_equal(turn[:3, 3:], 0)
            np.testing.assert_array_equal(turn[3:, :3], 0)
    for slot, (port, pair) in enumerate(center["gateways"]):
        peer, q, back = reciprocal(center, slot, peers)
        if not np.allclose(xyz[pair[0]], -xyz[pair[1]]):
            assert (center["sector_word"] >> port) % 2 != (peer["sector_word"] >> q) % 2
            continue
        byte = booked_words(center)[:, 30 + slot]
        source = port_frames(center, port)
        receiver = port_frames(peer, q)
        assert (center["sector_word"] >> port) % 2 == (peer["sector_word"] >> q) % 2
        axes = np.einsum("tij,ti->tj", source, receiver[:, :, 0])
        # An independent computation reconstructs all bits at the enrolled X launch.
        lower = min(int(center["owner"]), int(peer["owner"]))
        low_slot = slot if lower == int(center["owner"]) else back
        uniforms = np.stack([draw(t, sim.EXTERNAL, low_slot, (lower,), 8)[0] for t in range(1000)])
        passives[slot] = (port, receiver[:, :, 0], uniforms)
        signs = uniforms < ((1 - axes[:, :1]**2)/2)
        np.testing.assert_array_equal(np.packbits(signs, axis=1, bitorder="little").ravel(), byte)
        counts = np.array([int(b).bit_count() for b in byte])
        results = read_axis(axes, counts)
        # Opposite circular launches have identical sign probabilities at all native settings.
        circul = (np.array([0, 1, 1j]) / sqrt(2))
        np.testing.assert_array_equal(abs(axes @ circul)**2, abs(axes @ circul.conj())**2)
        assert results["held_squared_error_improvement_over_isotropic"] > results["held_improvement_99_radius"]
        assert results["registered_X_fidelity_from_train"] - results["registered_X_fidelity_99_radius"] > .5
        recorded.append({"source_port": port, "receiver_row": peer["reported_row"], "receiver_port": q,
                         "native_sign_bits_replayed": 8000, **results})
    assert len(recorded) == 2
    return {"center_row": center["reported_row"], "gateways": recorded,
            "port_3_controlled_relaunches": relaunch(center, passives)}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))

