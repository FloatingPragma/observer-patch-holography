"""First-booking coincident transverse reads on two enrolled native optical links."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ....row_22.lean_10m_evidence.colour_identity_readout import rotation_bank
from ....row_29.emitted_plane.measure import chord_in_receiver_frame
from . import active_propagation_lags as optical
from . import photon_routes_replay as routes

RESULT = Path(__file__).with_name("transverse_coincidence.json")
SWAP = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)


def enrollment(source, donor_row, receiver_row):
    data = json.loads(source.read_bytes())
    if source == routes.SOURCE:
        census = json.loads(routes.CENSUS.read_bytes())
        owners, links = census["enrolled_owners"], census["enrolled_links"]
        banks, clicks = routes.baseline_words(data, owners)[1]
    else:
        owners = data["owners"]
        links = data["reciprocal_links_low_high_slot_back_port_backport_active"]
        indices = [o["row"] - data["row_span"][0] for o in owners]

        def read(field, dtype, width):
            rec = data["retrieved"][field]
            raw = bytes.fromhex(rec["hex"])
            assert (
                sha256(raw).hexdigest() == rec["sha256"]
                and len(raw) == rec["byte_count"]
            )
            return np.frombuffer(raw, dtype).reshape(-1, width)[indices]

        banks = read("signs-1", "u1", 33)
        clicks = read("clicks-1", "<u2", 2)
        source_words = read("words", "<u2", 1)[:, 0]
        np.testing.assert_array_equal(source_words, [o["sector_word"] for o in owners])
    choose = [
        next(i for i, o in enumerate(owners) if o["row"] == x)
        for x in sorted((donor_row, receiver_row))
    ]
    a, b = choose
    (link,) = [e for e in links if e[0] == a and e[1] == b]
    assert link[6] and all(sum(i in e[:2] and e[6] for e in links) == 1 for i in choose)
    addresses = tuple(int(owners[i]["address"]) for i in choose)
    sectors = (sim.source_words(202, addresses, "native")[:, None] >> np.arange(12)) & 1
    np.testing.assert_array_equal(
        sim.source_words(202, addresses, "native"),
        [owners[i]["sector_word"] for i in choose],
    )
    rays = np.zeros((2, 12, 3))
    rays[:, :, 0] = 1
    draw = sim.wide_draws(202)
    for edge, (p, q) in enumerate(law.LABELLING):
        dot = (rays[:, p] * rays[:, q]).sum(axis=1)
        minus = np.clip((1 - (sectors[:, p] == sectors[:, q]) * dot**2) / 2, 0, 1)
        bits = draw(0, sim.INTERNAL, edge, addresses, 8) < minus[:, None]
        np.testing.assert_array_equal(
            np.packbits(bits, axis=1, bitorder="little")[:, 0], banks[choose, edge]
        )
        bank = rotation_bank(p, q)
        for site in (p, q):
            rays[:, site] = (
                bank[bits.sum(axis=1), sectors[:, site]] @ rays[:, site, :, None]
            )[..., 0]
    p, q = link[4:6]
    assert sectors[0, p] == sectors[1, q] == 0
    left, right = rays[0, p].copy(), rays[1, q].copy()
    minus = np.clip((1 - (left @ right) ** 2) / 2, 0, 1)
    bits = draw(0, sim.EXTERNAL, link[2], (addresses[0],), 8)[0] < minus
    byte = int(np.packbits(bits, bitorder="little")[0])
    assert byte == banks[a, 30 + link[2]] == banks[b, 30 + link[3]]
    gateway = rotation_bank(p, q)[:, 0]
    for i, site in ((0, p), (1, q)):
        rays[i, site] = gateway[bits.sum()] @ rays[i, site]
    draws = draw(0, sim.READER, 0, addresses, 24).reshape(2, 2, 12)
    np.testing.assert_array_equal(
        (draws < (1 - rays[:, None, :, 0] ** 2)) @ (1 << np.arange(12)), clicks[choose]
    )
    idx = int(donor_row > receiver_row)
    axis = chord_in_receiver_frame(addresses[idx], addresses[1 - idx])[:3]
    return (
        [left, right][idx],
        [left, right][1 - idx],
        axis,
        gateway,
        {
            "donor_row_port": [donor_row, (p, q)[idx]],
            "receiver_row_port": [receiver_row, (p, q)[1 - idx]],
            "source_receipt_sha256": sha256(source.read_bytes()).hexdigest(),
            "archive_shared_byte": byte,
            "archived_click_words_donor_receiver": clicks[
                [choose[idx], choose[1 - idx]]
            ].tolist(),
            "independent_archive_counts": {
                "internal_bank_bytes": 60,
                "shared_bank_bytes": 1,
                "terminal_bits": 48,
            },
        },
    )


def panel(u, w, g, gateway):
    P = np.eye(3) - np.outer(g, g)
    effects = [
        np.kron(a, b)
        for a, b in (
            (np.eye(3) - P, np.eye(3) - P),
            (P, np.eye(3) - P),
            (np.eye(3) - P, P),
            (P, P),
        )
    ]
    psi = np.kron(u, w)
    branches = [(psi + sign * SWAP @ psi) / 2 for sign in (1, -1)]

    def table(v, operators):
        return np.array([np.vdot(v, A @ v).real for A in operators])

    ordinary, signed = (
        table(psi, effects),
        np.array([table(b, effects) for b in branches]),
    )
    summed = signed.sum(axis=0)
    np.testing.assert_allclose(
        summed, (ordinary + ordinary[[0, 2, 1, 3]]) / 2, atol=1e-13
    )
    # The observed eight-shot turn rotates both analyzers too. For a retained
    # experiment one of the signs acts on the continuing pair, the other seven
    # on calibration copies. Every resulting count gives this same table.
    for U in gateway:
        pair = np.kron(U, U)
        transported = [pair @ E @ pair.conj().T for E in effects]
        np.testing.assert_allclose(table(pair @ psi, transported), ordinary, atol=2e-13)
        for j, b in enumerate(branches):
            np.testing.assert_allclose(
                table(pair @ b, transported), signed[j], atol=2e-13
            )
    transverse = P @ u
    fidelity = None
    if summed[2] > 1e-12 and np.linalg.norm(transverse) > 1e-12:
        delivered = np.zeros((3, 3), complex)
        for wave in branches:
            v = P @ (g.conj() @ wave.reshape(3, 3))
            delivered += np.outer(v, v.conj())
        np.testing.assert_allclose(np.trace(delivered), summed[2], atol=1e-13)
        fidelity = round(
            float(
                np.vdot(transverse, delivered @ transverse).real
                / (summed[2] * np.vdot(transverse, transverse).real)
            ),
            9,
        )

    def recorded_probabilities(values):
        assert np.min(values) >= -1e-12
        return np.round(np.clip(values, 0, 1), 9).tolist()

    return {
        "ordinary": recorded_probabilities(ordinary),
        "retained_plus": recorded_probabilities(signed[0]),
        "retained_minus": recorded_probabilities(signed[1]),
        "retained_all_signs": recorded_probabilities(summed),
        "retained_receiver_only_fidelity_to_donor_transverse_projection": fidelity,
    }


def run():
    tests = []
    for source, a, b in (
        (optical.SOURCE, 9322124, 9322116),
        (routes.SOURCE, 7961444, 7961449),
    ):
        u, w, g, turns, record = enrollment(source, a, b)
        h = np.cross(g, np.eye(3)[np.argmin(abs(g))])
        h /= np.linalg.norm(h)
        v = np.cross(g, h)
        np.testing.assert_allclose(
            np.array([g, h, v]) @ np.array([g, h, v]).T, np.eye(3), atol=1e-13
        )
        record["panels"] = {
            key: panel(x, y, g, turns)
            for key, x, y in (
                ("original_both_endpoints", u, w),
                ("original_donor_longitudinal_receiver", u, g),
                ("longitudinal_both", g, g),
                ("horizontal_vertical", h, v),
                ("circular_longitudinal", (h + 1j * v) / np.sqrt(2), g),
            )
        }
        tests.append(record)
    return {
        "first_booking": 1,
        "table_order": ["neither_transverse", "donor_only", "receiver_only", "both"],
        "scope": "Transported projectors resolve polarization relative to the calibrated geometric chord. The retained sign acts on physical stocks in the intervention; ordinary formation measures calibration copies. Probabilities are exact finite model predictions. A longitudinal reference is not identified as an energy vacuum.",
        "links": tests,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RESULT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif result != json.loads(RESULT.read_bytes()):
        raise ValueError("Coincidence receipt differs")
    print(json.dumps(result, indent=2))
