"""Audit access to the weighed energy-3 compact sector at recorded Level 202 gates."""

import argparse
import gzip
from hashlib import file_digest, sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from model.executable_model.carrier import CELL_SEAMS

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
RECEIPT = HERE.parent / "defect_comparison/electron_decision/criterion.json"
ARCHIVE = "runs/level202-r3000/level202-central.json"
PORT_REGISTER_SHA256 = "8b5d5f4de59faa63cf13df56eb504d4cfe29d5d4247fe4679a9bc9e7a65aaaca"
BATCH = 262_144


def require(condition, message):
    if not np.all(condition):
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def read_json(path, expected=None):
    raw = path.read_bytes()
    require(expected is None or sha256(raw).hexdigest() == expected, f"Changed input: {path}")
    return json.loads(raw)


def check_projectors(audit, mouth_table):
    adjacency = np.zeros((12, 12), dtype=np.int64)
    for a, b in CELL_SEAMS:
        adjacency[a, b] = adjacency[b, a] = 1
    require(np.array_equal(adjacency.sum(axis=0), np.full(12, 5)), "Wrong internal cell degree")
    projectors = []
    for index, row in enumerate(audit["frames"]):
        mouths = row["mouths_by_slot"]
        numerator = np.asarray(row["projector_numerators"], dtype=np.int64)
        denom = row["projector_denominator"]
        require(row["frame"] == index and mouths == mouth_table[index], "Frame mismatch")
        require(np.array_equal(numerator, numerator.T), "Projector differs from its transpose")
        require(np.array_equal(numerator @ numerator, denom * numerator), "Wrong projector square")
        require(np.trace(numerator) == 2 * denom, "Expected two compact directions")
        require(numerator[:, mouths] == 0, "Compact sector has gateway support")
        require((5 * np.eye(12, dtype=np.int64) - adjacency) @ numerator == 6 * numerator,
                "Compact sector is not at 3 exchange units")
        projectors.append((numerator, denom))
    return adjacency, projectors


def proper_charts():
    chart_book = read_json(LAW / "coupled/gauge/atomic-rechart.json")
    return np.asarray([item["map"] for item in chart_book["port_maps_and_native_word_witnesses"]])


def all_mouth_layouts(adjacency, mouths_by_frame, projectors):
    """Construct every dark energy-3 subspace independently and check exact closure."""
    identity = np.eye(12, dtype=np.int64)
    path_two = adjacency @ adjacency
    antipode = (identity + adjacency + path_two == 0).argmax(axis=1)
    require(np.count_nonzero(identity + adjacency + path_two == 0, axis=1) == 1,
            "Expected one antipode per vertex")
    require(antipode[antipode] == np.arange(12), "Antipodes must pair vertices")
    representatives = np.minimum(np.arange(12), antipode)
    # Energy 3 means adjacency eigenvalue -1. Pair-even vectors at -1 have
    # zero sum across the six pairs. On the odd sector A^2 acts as 5I,
    # so there is no additional -1 vector with an antipodal difference.
    flip = identity[antipode]
    require(adjacency @ flip == flip @ adjacency, "Antipodal reflection changed adjacency")
    require(path_two @ (identity - flip) == 5 * (identity - flip), "Wrong odd spectrum")
    require(adjacency @ (identity + flip) == np.ones((12, 12), dtype=np.int64) - identity - flip,
            "Wrong even quotient")
    h_twice = 5 * identity - adjacency
    layouts = {}
    mixing_contacts = {}
    for mouths in combinations(range(12), 3):
        active = ~np.isin(representatives, representatives[list(mouths)])
        pairs = len(set(representatives[active]))
        denom = 2 * pairs
        numerator = np.where(active[:, None] & active,
                             pairs * (representatives[:, None] == representatives) - 1, 0)
        require(numerator @ numerator == denom * numerator, "Wrong compact projector square")
        require(np.trace(numerator) == denom * (pairs - 1), "Wrong compact dimension")
        require(numerator[:, mouths] == 0, "Unexpected amplitude at a gateway")
        require(h_twice @ numerator == numerator @ h_twice, "Internal exchange mixes the subspace")
        require(h_twice @ numerator == 6 * numerator, "Wrong compact energy")
        # Extending the projector by zero on every other cell makes it
        # annihilate both endpoints of an incident mouth-to-mouth exchange.
        # The test below deliberately changes the internal schedule instead.
        for port in mouths:
            for target in np.flatnonzero(adjacency[port]):
                transposition = np.arange(12)
                transposition[port], transposition[target] = target, port
                mix = bool(np.any(numerator[transposition] != numerator[:, transposition]))
                entry = int(numerator[target, target])
                require(mix == (entry != 0), "Broken isolated internal contact control")
                mixing_contacts[mouths, port, int(target)] = mix
        layouts[mouths] = (numerator, denom)
    for mouths, (numerator, denom) in zip(mouths_by_frame, projectors, strict=True):
        other, divisor = layouts[tuple(sorted(mouths))]
        require(numerator * divisor == other * denom, "Registered projector differs from exact quotient")
    charts = proper_charts()
    require(charts.shape == (60, 12) and len(np.unique(charts, axis=0)) == 60, "Incomplete chart list")
    require(np.sort(charts, axis=1) == np.arange(12), "Chart must be a permutation")
    for perm in charts:
        require(adjacency[np.ix_(perm, perm)] == adjacency, "Chart changed the carrier")
        for mouths, (numerator, denom) in layouts.items():
            translated = tuple(sorted(perm[list(mouths)]))
            other, divisor = layouts[translated]
            require(numerator * divisor == other[np.ix_(perm, perm)] * denom,
                    "Chart changed compact overlap")
    return {"three_mouth_layouts": len(layouts),
            "layout_and_proper_chart_checks": len(layouts) * len(charts),
            "isolated_inward_contacts_checked": len(mixing_contacts),
            "isolated_inward_contacts_that_can_mix": sum(mixing_contacts.values())}


def catalogued_births(data, registry, mouths_by_frame, adjacency, projectors):
    result = {}
    for board in ("l13", "l202"):
        meta = registry["boards"][board]
        descriptor = meta["descriptorDownload"]
        raw = (data / descriptor["file"]).read_bytes()
        require(sha256(raw).hexdigest() == descriptor["sha256"], "Changed compressed descriptors")
        decoded = gzip.decompress(raw)
        require(sha256(decoded).hexdigest() == meta["descriptorsSHA256"], "Changed descriptors")
        layout = np.dtype([tuple(field) for field in registry["descriptorFields"]])
        require(layout.itemsize == registry["bytesPerDescriptor"] == 44, "Wrong descriptor layout")
        rows = np.frombuffer(decoded, dtype=layout)
        require(len(rows) == meta["indexed"] and np.all(rows["source"][1:] > rows["source"][:-1]),
                "Wrong birth population")
        require(rows["predicate_mask"] == 511, "Descriptor is not certified")
        for side in ("source", "partner"):
            frames = rows[side + "_frame"]
            gateways = rows[side + "_gateway"]
            targets = rows[side + "_target"]
            require(mouths_by_frame[frames, rows[side + "_slot"]] == gateways, "Wrong birth mouth")
            require(adjacency[gateways, targets] == 1, "Inward control requires one internal swap")
            for frame, (numerator, denom) in enumerate(projectors):
                mask = frames == frame
                require(numerator.diagonal()[gateways[mask]] == 0, "Untreated birth overlaps")
                require(3 * numerator.diagonal()[targets[mask]] == denom, "Wrong inward control weight")
        result[board] = {"indexed_births": int(len(rows)),
                         "untreated_endpoints_with_compact_weight": 0,
                         "endpoints_with_one_third_after_supplied_swap": int(2 * len(rows)),
                         "descriptor_sha256": meta["descriptorsSHA256"]}
    return result


def read_native_bookings(material, port_register, mouths_by_frame, projectors):
    path = LAW / ARCHIVE
    archive = read_json(path if path.exists() else LAW / "v3" / ARCHIVE)
    n = archive["buffered_owners"]
    hashes = archive["inputs_sha256"]
    inputs = {}
    for name, dtype, width in (("rows.u8", "u1", 48), ("keys.u64", "<u8", None),
                               ("neighbors.u32", "<u4", 3), ("reverse.u8", "u1", 3),
                               ("core-mask.u8", "u1", None)):
        require(digest(material / name) == hashes[name], f"Changed archive member: {name}")
        shape = (n, width) if width else (n,)
        inputs[name] = np.memmap(material / name, dtype=dtype, mode="r", shape=shape)
    rows, keys, neighbors, reverse, core = inputs.values()
    require(np.count_nonzero(core) == archive["reporting_owners"], "Wrong reporting core")
    require(np.array_equal(core, core.astype(bool)), "Invalid report mask")
    charts = proper_charts()
    signed = np.stack((charts, np.argsort(charts, axis=1)), axis=1).reshape(-1, 12)
    require(len(signed) == 120, "Wrong signed chart menu")
    chart = port_register["boards"]["l202"]
    require(chart["source_sha256"]["keys.u64"] == hashes["keys.u64"], "Wrong frame key register")
    child = np.asarray(port_register["child_frames"])

    def addresses(owners, slots):
        offsets = keys[owners]
        frame = np.full(len(owners), chart["root_frame"], dtype=np.int64)
        for shift in reversed(range(chart["chart_depth"])):
            frame = child[frame, (offsets >> (2 * shift)) & 3]
        return frame, mouths_by_frame[frame, slots]

    diagonals = np.asarray([numerator.diagonal() for numerator, _ in projectors])
    counts = dict(formed_reporting_endpoints=0, both_reporting_births=0,
                  all_booked_terminal_comparisons=0, booked_formed_comparisons=0,
                  booked_formed_to_third_observer=0, inward_terminal_addresses=0)
    for start in range(0, n, BATCH):
        end = min(start + BATCH, n)
        block = rows[start:end]
        report = core[start:end] != 0
        born = np.flatnonzero(report & (block[:, 2] == 2)) + start
        birth_slot = rows[born, 3]
        require(birth_slot < 3, "Missing birth partner")
        parents = neighbors[born, birth_slot]
        back = reverse[born, birth_slot]
        require((parents < n) & (back < 3), "Birth partner unavailable")
        require(rows[parents, 2] == 2, "Partner lacks formed reading")
        require(rows[parents, 3] == back, "Partner names wrong gateway")
        require(neighbors[parents, back] == born, "Partner does not point back")
        require(rows[born, 4 + birth_slot] >> 4 == 1, "Formation record is not strict")
        counts["formed_reporting_endpoints"] += len(born)
        counts["both_reporting_births"] += int(np.count_nonzero((born < parents) & (core[parents] != 0)))

        booked = np.flatnonzero(report & (block[:, 22] == 1)) + start
        booked_rows = rows[booked]
        slot = booked_rows[:, 23]
        require(slot < 3, "Booked slot is outside the cell")
        targets = neighbors[booked, slot]
        opposite = reverse[booked, slot]
        require((targets < n) & (opposite < 3), "Booked receiver unavailable")
        source_frames, source_mouth = addresses(booked, slot)
        receiver_frames, receiver_mouth = addresses(targets, opposite)
        require(booked_rows[:, 25] == source_mouth, "Recorded sending mouth mismatch")
        require(booked_rows[:, 26] == receiver_mouth, "Recorded receiving mouth mismatch")
        require(booked_rows[:, 27] == source_mouth, "Native address launch differs from mouth")
        require(signed[booked_rows[:, 24], source_mouth] == receiver_mouth, "Chart missed receiving mouth")
        require(booked_rows[:, 28] == receiver_mouth, "Recorded arrival differs from mouth")
        # Read the compact weight at the actual recorded addresses. A positive
        # diagonal would mean the booked one-port comparison overlaps the mode.
        counts["inward_terminal_addresses"] += int(np.count_nonzero(
            (diagonals[source_frames, booked_rows[:, 27]] != 0) |
            (diagonals[receiver_frames, booked_rows[:, 28]] != 0)))
        formed = booked_rows[:, 2] == 2
        actual = booked[formed]
        mates = neighbors[actual, rows[actual, 3]]
        counts["all_booked_terminal_comparisons"] += len(booked)
        counts["booked_formed_comparisons"] += len(actual)
        counts["booked_formed_to_third_observer"] += int(np.count_nonzero(targets[formed] != mates))
    require(counts["inward_terminal_addresses"] == 0, "Found a recorded terminal compact overlap")
    return counts | {"source_rows_sha256": hashes["rows.u8"], "signed_chart_words": len(signed)}


def run(data, material):
    binding = read_json(RECEIPT)
    registered = binding["inputs_sha256"]
    registry = read_json(data / "catalogue-birth-coverage.json", registered["catalogue-birth-coverage.json"])
    audit = read_json(data / "compact-exchange-audit.json", registered["compact-exchange-audit.json"])
    port_register = read_json(data / "material-ports.json", PORT_REGISTER_SHA256)
    mouths = np.asarray(port_register["material_ports_by_slot"], dtype=np.int64)
    adjacency, projectors = check_projectors(audit, mouths.tolist())
    return {"law": "Reciprocal Seam", "compact_exchange_energy": 3,
            "exact_layout_audit": all_mouth_layouts(adjacency, mouths, projectors),
            "catalogue": catalogued_births(data, registry, mouths, adjacency, projectors),
            "native_level202": read_native_bookings(material, port_register, mouths, projectors),
            "scope": "Strict gateway births and native booked address records. The exact compact weights follow from the port records and projector on the specified exchange apparatus."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True, help="Collider docs/LSS/data directory")
    parser.add_argument("--material", type=Path, required=True, help="Authenticated Level 202 material directory")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.data, args.material)
    encoded = json.dumps(result, indent=2) + "\n"
    path = HERE / "result.json"
    if args.write:
        path.write_text(encoded)
    else:
        require(path.read_text() == encoded, "The archived compact-selection comparison differs")
    print(encoded, end="")


if __name__ == "__main__":
    main()
