"""Check two native matter-wave interpretations on the certified Level 202 core."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
V3 = HERE.parents[1] / "v3"


def check_file(path, digest):
    with path.open("rb") as stream:
        if file_digest(stream, "sha256").hexdigest() != digest:
            raise ValueError(f"Digest mismatch for {path.name}")


def journal_check(directory, receipt, material, core, graph, reverse, keys, center):
    journal = directory / receipt["journal"]
    check_file(journal, receipt["journal_file_sha256"])
    with np.load(journal, allow_pickle=False) as packed:
        origins = np.cumsum(packed["offset_delta"], dtype="<u8")
        arrivals = np.cumsum(packed["version_delta"], dtype="<i4")
        reads = packed["port_and_load"]
    if (len(origins) != receipt["origin_count"] or np.any(origins[:-1] >= origins[1:])
            or int(arrivals.max()) != receipt["last_exact_version"]):
        raise ValueError("Unexpected central journal")

    def arrival(i):
        index = np.searchsorted(origins, keys[i])
        if index == len(origins) or keys[i] != origins[index] or material[i, 0] != (reads[index] & 3):
            raise ValueError("Origin missing or its sharp read disagrees")
        return int(arrivals[index])

    def neighbors(i):
        if not core[i] or material[i, 47] != 1:
            raise ValueError("Endpoint outside certified core")
        enrolled = []
        for slot, peer in enumerate(graph[i]):
            back = reverse[i, slot]
            if not core[peer] or graph[peer, back] != i:
                raise ValueError("Test stencil crosses the interior or lacks a reciprocal port")
            local_vote = (int(material[i, 7]) >> slot) & 1
            peer_vote = (int(material[peer, 7]) >> int(back)) & 1
            if local_vote and peer_vote:
                enrolled.append(int(peer))
        return enrolled

    rings = [[center]]
    seen = {center}
    for depth in (1, 2):
        ring = sorted({j for i in rings[-1] for j in neighbors(i)} - seen)
        if any(arrival(i) != depth for i in ring):
            raise ValueError("Native graph and central arrival register disagree")
        rings.append(ring)
        seen.update(ring)
    if arrival(center) != 0 or any(np.count_nonzero(arrivals == t) != len(ring)
                                    for t, ring in enumerate(rings)):
        raise ValueError("Certified stencil omits a central arrival")

    records = {}
    for kind in ("retained", "newly_arrived"):
        def value(depth, t):
            return int(depth <= t) if kind == "retained" else int(depth == t)

        stencil = []
        for layer, ring in enumerate(rings):
            for i in ring:
                peers = neighbors(i)
                f = [value(layer, t) for t in range(3)]
                lap = sum(value(arrival(j), 1) - f[1] for j in peers)
                accel = f[2] - 2*f[1] + f[0]
                stencil.append({"origin_offset": int(keys[i]), "first_version": layer,
                                "enrolled_degree": len(peers), "reads_at_0_1_2": f,
                                "laplacian_at_1": lap, "second_difference_at_1": accel})

        # Restrict to degree-three stencils, so normalizing by degree cannot fix the mismatch.
        # Two independent rows uniquely determine both coefficients. Check every other row.
        full = [r for r in stencil if r["enrolled_degree"] == 3]
        coeff = [(r["laplacian_at_1"], -r["reads_at_0_1_2"][1], r["second_difference_at_1"])
                 for r in full]
        fit = None
        for i, (x, y, z) in enumerate(coeff):
            for j, (s, t, u) in enumerate(coeff[:i]):
                det = x*t - y*s
                if det:
                    fit = (j, i, Fraction(z*t - y*u, det), Fraction(x*u - z*s, det))
                    break
            if fit is not None:
                break
        if fit is None:
            raise ValueError("Stencil fails to distinguish wave and gap coefficients")
        j, i, a, b = fit
        misses = [idx for idx, (x, y, z) in enumerate(coeff) if a*x + b*y != z]
        records[kind] = {
            "unrestricted_fit_coefficients": {"a": str(a), "b": str(b)},
            "fitting_rows": [full[j], full[i]], "degree_three_rows": len(full),
            "contradictory_rows": [full[idx] for idx in misses],
            "uniform_coefficients_exist": not bool(misses),
        }
    return {"origin_count": len(origins), "last_certified_version": int(arrivals.max()),
            "first_reachable_halo_version": receipt["first_halo_version"],
            "central_owner_booked_material_clock": bool(material[center, 22] == 1),
            "version_0_1_2_shell_sizes": list(map(len, rings)), "fields": records}


def material_check(material, core, graph, reverse):
    counts = Counter()
    for start in range(0, len(core), 250_000):
        block = material[start:start+250_000]
        issued = np.flatnonzero(core[start:start+len(block)] & (block[:, 22] == 1)) + start
        peer = graph[issued, material[issued, 23]]
        inside = core[peer] == 1
        counts["core_source_bookings"] += len(issued)
        counts["source_and_receiver_in_core"] += int(inside.sum())
        counts["receivers_with_an_emission_in_core"] += int(np.sum(inside & (material[peer, 22] == 1)))
        counts["held_reference_bookings"] += int(np.count_nonzero(material[issued, 2] == 1))
        counts["formed_pair_bookings"] += int(np.count_nonzero(material[issued, 2] == 2))
        same_axis = (material[issued, 34] & 3) == (material[issued, 34] >> 2)
        selected = issued[inside & same_axis & (material[issued, 2] == 2) & (material[issued, 29] <= 24)]
        strict = material[selected, 3]
        route = material[selected, 23]
        partner = graph[selected, strict]
        receiver = graph[selected, route]
        complete = (core[partner] == 1) & (partner != receiver)
        selected, partner, receiver = selected[complete], partner[complete], receiver[complete]
        back = reverse[selected, material[selected, 23]]
        raw, corrected = material[selected, 35], material[selected, 36]
        expected_copy = 16 + 2*(raw & 1) + (corrected & 1)
        if (np.any(material[receiver, 37+back] != expected_copy)
                or np.any(material[partner, 46] != (raw >> 1) + (corrected & 2))
                or np.any(material[partner, 45] != (material[selected, 34] >> 2))):
            raise ValueError("Original partner or receiver did not confirm the measurement")
        opposite = (corrected & 1) != (corrected >> 1)
        for label, mask in (("idle", material[selected, 29] == 0),
                            ("one_port_pulse", material[selected, 29] != 0)):
            counts[label+"_equal_axis_original_pair_reads"] += int(mask.sum())
            counts[label+"_opposite_signs"] += int(np.count_nonzero(mask & opposite))
    return dict(counts)


def run(material_dir, receipt_path):
    receipt = json.loads(receipt_path.read_text())
    if not receipt["material_boundary"]["core_certified"] or receipt["level"] != 202:
        raise ValueError("Expected the certified Level 202 run")
    names = ("rows.u8", "neighbors.u32", "reverse.u8", "keys.u64", "core-mask.u8", "geometry.json")
    for name in names:
        check_file(material_dir / name, receipt["inputs_sha256"][name])
    n = receipt["buffered_owners"]
    def array(name, dtype, shape):
        return np.memmap(material_dir / name, dtype=dtype, mode="r", shape=shape)
    material = array("rows.u8", "u1", (n, 48))
    core = array("core-mask.u8", "u1", (n,))
    graph = array("neighbors.u32", "<u4", (n, 3))
    reverse = array("reverse.u8", "u1", (n, 3))
    keys = array("keys.u64", "<u8", (n,))
    center = json.loads((material_dir / "geometry.json").read_text())["center_index"]
    if int(keys[center]) + int(receipt["key_offset_base"]) != int(receipt["observer_native_address"]):
        raise ValueError("Test stencil is centered on the wrong native observer")
    return {
        "release": receipt["release"], "level": 202, "seed": receipt["base_seed"],
        "reporting_owners": int(core.sum()), "observer_native_address": receipt["observer_native_address"],
        "inputs_sha256": {name:receipt["inputs_sha256"][name] for name in names},
        "central_journal_sha256": receipt["journal_file_sha256"],
        "material_readers": material_check(material, core, graph, reverse),
        "central_journal": journal_check(receipt_path.parent, receipt, material, core, graph, reverse, keys, center),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material_dir", type=Path)
    parser.add_argument("--receipt", type=Path, default=V3 / "runs/level202-r3000/level202-central.json")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.material_dir, args.receipt)
    if args.verify:
        if result != json.loads((HERE / "results.json").read_text()):
            raise ValueError("Results differ from the registered audit")
    else:
        print(json.dumps(result, indent=2))
