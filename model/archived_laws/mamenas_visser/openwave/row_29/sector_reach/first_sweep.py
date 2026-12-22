"""Compare the first archived polarization reads with held gateway turns."""

import argparse
from hashlib import sha256
import json
from math import comb
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation.lss202_geometry.topology import Topology
from model.experiments.mamenas_visser_formation.lss202_records import RecordArchive


PORTS = np.arange(12)
NEGATIVES = np.array([word.bit_count() for word in range(1 << sim.SHOTS)])
FAIR_BANK = np.array([comb(sim.SHOTS, n) for n in range(sim.SHOTS + 1)]) / (
    1 << sim.SHOTS
)
KINDS = ("antipodal", "opposite_sector", "same_sector")
RECEIPT = Path(__file__).with_name("first-sweep.json")


def click_probabilities(stocks):
    return np.clip(1 - np.sum(np.abs(stocks[..., [0, 3]]) ** 2, axis=-1), 0, 1)


def turn(stocks, rows, port, pair, counts):
    for count in range(1, sim.SHOTS + 1):
        active = rows[counts == count]
        stocks[active, port] = stocks[active, port] @ sim.rotation(*pair, count).T


def run(path, topology):
    top = Topology.load(topology)
    digest = top.digest()
    with path.open("rb") as stream:
        archive = RecordArchive(stream)
        meta = archive.metadata
        if meta["topology_digest"] != digest or meta["arm"] != "native":
            raise ValueError("Expected the certified native record and its topology")
        for key, expected in meta["records_sha256"].items():
            if (
                sha256(memoryview(archive.map_array(key)).cast("B")).hexdigest()
                != expected
            ):
                raise ValueError(f"Record digest differs for {key}")
        banks = np.array(archive.map_array("sign_banks")[0])
        words = np.array(archive.map_array("words"))
        archived_clicks = np.array(archive.map_array("click_words")[0])
        owner_bytes = np.array(archive.map_array("owner_bytes"))

    core = np.flatnonzero(top.distance <= meta["radius"])
    layout = top.as_slice()
    owners = tuple(layout.owners[i] for i in core)
    encoded = b"".join(owner.to_bytes(52, "big") for owner in owners)
    if encoded != owner_bytes.tobytes():
        raise ValueError("Archive addresses differ from the certified core")
    index = np.full(len(top.distance), -1, dtype=int)
    rows = np.arange(len(core))
    index[core] = rows
    sectors = (words[:, None] >> PORTS) & 1
    stocks = np.where(sectors[..., None], sim.Y, sim.X).astype(complex)
    for slot, (p, q) in enumerate(law.LABELLING):
        counts = NEGATIVES[banks[:, slot]]
        for port in (p, q):
            turn(stocks, rows, port, (p, q), counts)

    before = click_probabilities(stocks)
    draw = sim.wide_draws(meta["level"])
    draws = draw(0, sim.READER, 0, owners, 24).reshape(-1, 2, 12)
    held = draws < before[:, None, :]
    kinds = np.full(before.shape, -1, dtype=int)
    # The two endpoints of every first-sweep gateway use distinct stock slots.
    # Classify only contacts with both endpoints inside the recorded core.
    vectors, _ = law.port_vectors()
    edges = np.zeros(len(KINDS), dtype=int)
    nonzero_banks = np.zeros_like(edges)
    source_contrasts = []
    for pair, (a, a_slot, b, b_slot) in layout.links.items():
        p, q = pair
        left, right = index[a], index[b]
        both = (left >= 0) & (right >= 0)
        left_core, right_core = left[both], right[both]
        left_slots, right_slots = a_slot[both], b_slot[both]
        shared = banks[left_core, 30 + left_slots]
        np.testing.assert_array_equal(shared, banks[right_core, 30 + right_slots])

        overlap = np.einsum(
            "ij,ij->i", stocks[left_core, p].conj(), stocks[right_core, q]
        )
        p_negative = np.clip((1 - np.abs(overlap) ** 2) / 2, 0, 1)
        for slot in np.unique(left_slots):
            enrolled = left_slots == slot
            uniforms = draw(
                0,
                sim.EXTERNAL,
                int(slot),
                tuple(owners[i] for i in left_core[enrolled]),
                sim.SHOTS,
            )
            bits = uniforms < p_negative[enrolled, None]
            np.testing.assert_array_equal(
                np.packbits(bits, axis=1, bitorder="little")[:, 0], shared[enrolled]
            )

        antipodal = np.array_equal(vectors[p], -vectors[q])
        same = sectors[left_core, p] == sectors[right_core, q]
        labels = np.zeros(len(same), dtype=int) if antipodal else 1 + same.astype(int)
        kinds[left_core, p] = kinds[right_core, q] = labels
        edges += np.bincount(labels, minlength=len(KINDS))
        nonzero_banks += np.bincount(labels[shared != 0], minlength=len(KINDS))

        if not antipodal and same.any():
            for row, port in ((left_core, p), (right_core, q)):
                waiting = stocks[row[same], port]
                fair = sum(
                    weight * click_probabilities(waiting @ sim.rotation(*pair, n).T)
                    for n, weight in enumerate(FAIR_BANK)
                )
                source_contrasts.extend(fair - before[row[same], port])

        for rows, slots, port in ((left, a_slot, p), (right, b_slot, q)):
            keep = rows >= 0
            selected = rows[keep]
            turn(
                stocks,
                selected,
                port,
                pair,
                NEGATIVES[banks[selected, 30 + slots[keep]]],
            )

    native = draws < click_probabilities(stocks)[:, None, :]
    np.testing.assert_array_equal(native @ (1 << PORTS), archived_clicks)
    both_native = native[:, 0] & native[:, 1]
    both_held = held[:, 0] & held[:, 1]
    counts = {}
    for i, kind in enumerate(KINDS):
        used = kinds == i
        counts[kind] = {
            "gateways": int(edges[i]),
            "gateways_with_at_least_one_negative_sign": int(nonzero_banks[i]),
            "endpoint_click_bits_changed_A_B": np.count_nonzero(
                (native ^ held) & used[:, None, :], axis=(0, 2)
            ).tolist(),
            "coincidences_added": int(
                np.count_nonzero(both_native & ~both_held & used)
            ),
            "coincidences_removed": int(
                np.count_nonzero(both_held & ~both_native & used)
            ),
        }
    assert counts["antipodal"]["endpoint_click_bits_changed_A_B"] == [0, 0]
    contrasts = np.asarray(source_contrasts)
    assert contrasts.size == 2 * counts["same_sector"]["gateways"]
    return {
        "sweep": 1,
        "reported_owners": len(core),
        "certified_topology_sha256": digest,
        "archive_array_sha256": meta["records_sha256"],
        "individual_archived_detector_bits_reproduced": int(native.size),
        "reciprocal_core_gateways": counts,
        "same_sector_endpoint_orthogonal_minus_aligned_source_controls": {
            "endpoints": int(contrasts.size),
            "absolute_changes_at_least_0p01": int(
                np.count_nonzero(abs(contrasts) >= 0.01)
            ),
            "absolute_change_quantiles_10_50_90": np.quantile(
                abs(contrasts), [0.1, 0.5, 0.9]
            )
            .round(10)
            .tolist(),
            "maximum_absolute_change": round(float(np.max(abs(contrasts))), 10),
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    output = json.dumps(run(args.records, args.topology), indent=2) + "\n"
    if args.write:
        RECEIPT.write_text(output)
    elif output != RECEIPT.read_text():
        raise ValueError("First-sweep comparison differs from the receipt")
    print(output, end="")
