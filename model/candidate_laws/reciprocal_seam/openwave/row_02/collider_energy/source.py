"""Rebuild the two-meter sufficient statistics from the pinned collider deposits."""

from collections import Counter
import gzip
from hashlib import sha256
import json
import struct

import numpy as np


REVISION = "a08d3f44a9f9a5b7c048dfb73780d8423566e2f6"
PINS = {
    "archive-index/manifest.json": "b95a0fa40ece4877b32d0d6496bf8415516a7abfa59c6dae75bcd80873da6bb9",
    "encounter-interventions.json": "72f42096c360bf183c6dd1a3ade9c808fe396ab08c4556f09f2081991221b5de",
    "encounters-l13.json.gz": "e1aa8bbe5fc5b8d7643ed194e6adbb407948dd4d89f092334faebde6e4e48214",
    "encounters-l202.json.gz": "a3444172b1864e3082351f2e2ce6df22ae21947708d82f911cae8b9ecde4afe9",
}
BOARDS = ("l13", "l202")
CLASSES = ("supplemental", "single_seam_dipole", "path_with_internal_face_sum",
           "extended_balanced_path", "branched_component")
RELATIONS = ("different", "same", "incomplete")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def pinned(path, expected):
    raw = path.read_bytes()
    if path.suffix == ".json":
        # Git stores these JSON blobs with LF. Windows checkouts can expand
        # their line endings. Every compressed transport is checked byte for byte.
        raw = raw.replace(b"\r\n", b"\n")
    require(sha256(raw).hexdigest() == expected, f"Source checksum differs for {path.name}")
    return raw


def source_columns(directory, spec, layout):
    packed = pinned(directory / spec["file"], spec["compressed_sha256"])
    raw = gzip.decompress(packed)
    n = spec["rows"]
    require(sha256(raw).hexdigest() == spec["expanded_sha256"] and
            raw[:12] == b"LDCIDX01" + struct.pack("<I", n), "Invalid expanded source shard")
    offset = 12
    columns = {}
    for name, fmt in layout:
        columns[name] = np.frombuffer(raw, dtype=fmt, count=n, offset=offset)
        offset += n * np.dtype(fmt).itemsize
    address = np.cumsum(columns["source_delta"], dtype=np.int64)
    require(offset == len(raw) and (address[0], address[-1]) == (spec["source_min"], spec["source_max"])
            and np.all(np.diff(address) > 0), "Invalid address sequence or shard extent")
    return columns, address


def births(data, manifest, board, meeting_rows):
    shape = np.array([0] + [CLASSES.index(manifest["classes"][str(i)])
                             for i in range(1, len(manifest["classes"]) + 1)])
    population = manifest["boards"][board]
    histogram = Counter()
    witnesses = {}
    meeting_ends = {min(r["offset_" + side], r["partner_" + side])
                    for r in meeting_rows for side in ("a", "b")}
    participants = {}
    protected = Counter()
    previous = -1
    for spec in population["shards"]:
        cols, source = source_columns(data / "archive-index", spec, manifest["columns"])
        require(previous < source[0], "Source offsets repeat across shards")
        previous = source[-1]
        # The release reports all held-write histories closed. Check every
        # flag explicitly before treating its encoder's integer as a reading.
        site = cols["site_delta"].astype(int)
        require(not np.any(cols["fixed_flags"] & manifest["fixed_flags"]["censored"]),
                "Unclosed source in the registered cohort")
        require(np.array_equal(site, cols["added_strict"].astype(int) - cols["removed_strict"]),
                "Strict-count difference disagrees with site work")
        types = shape[cols["shape_class"]]
        known = types != 0
        require(np.all(np.isin(cols["birth_sign"], (-1, 1))) and np.all(
            (cols["native_bond_half_gaps"] >= 0) == known), "Invalid calibration signature")
        # A meeting may name either end of the birth. The collider index orders
        # the two native addresses independently of the signed stock orientation.
        partner = source + cols["partner_relative"]
        require(np.all(source < partner), "Birth endpoints are not ordered")
        for loc in (s for s in meeting_ends if source[0] <= s <= source[-1]):
            i = np.searchsorted(source, loc)
            require(i < len(source) and source[i] == loc, "Meeting has no indexed birth")
            participants[loc] = (int(partner[i]), int(cols["formation_rank"][i]),
                                 int(cols["birth_sign"][i]), int(cols["native_bond_half_gaps"][i]))
        one = cols["native_bond_half_gaps"] == 1
        outcomes = np.column_stack([cols[k][one] for k in ("added_strict", "removed_strict", "changed_homes")])
        values, freq = np.unique(outcomes, axis=0, return_counts=True)
        for value, count in zip(values, freq, strict=True):
            protected[tuple(map(int, value))] += int(count)
        cells = np.column_stack((types, cols["birth_sign"], cols["native_bond_half_gaps"],
                                 site, cols["bond_delta"]))
        keys, first, counts = np.unique(cells, axis=0, return_index=True, return_counts=True)
        for key, i, count in zip(keys, first, counts, strict=True):
            point = tuple(map(int, key))
            histogram[point] += int(count)
            if point not in witnesses:
                loc = int(source[i])
                witnesses[point] = (loc, loc + int(cols["partner_relative"][i]))
    require(sum(histogram.values()) == population["rows"] and
            sum(v for k, v in histogram.items() if k[0] == 0) == population["counts"]["supplemental"]["sources"],
            "Source population differs")
    paired = Counter()
    for r in meeting_rows:
        prices, preloads = [], []
        for side in ("a", "b"):
            home, peer = r["offset_" + side], r["partner_" + side]
            loc = min(home, peer)
            high, rank, sign, price = participants[loc]
            require(high == max(home, peer) and rank == r["rank_" + side] < r["contact_rank"],
                    "Meeting's birth address or order differs")
            prices.append(price)
            preloads.append(1 + sign if home == loc else 1 - sign)
        if prices == [1, 1]:
            paired[(r["kind"], *preloads)] += 1
    return {"births": [[*key, count, *witnesses[key]] for key, count in sorted(histogram.items())],
            "one_half_gap_added_removed_changed_homes": [[*key, count] for key, count in sorted(protected.items())],
            "two_one_half_gap_meetings_relation_restored_loads": [
                [*key, count] for key, count in sorted(paired.items())]}


def encounters(release, board):
    values = release["boards"][board]
    counts = Counter()
    rows = []
    for relation in RELATIONS:
        report = values["by_footprint_relation"][relation]
        require(report["censored"] == 0 and report["comparisons"] == report["closed"],
                "Encounter has an unclosed arm")
        for r in report["joint_work_and_contact"]:
            key = (r["joint_contact"], r["site_interaction_gaps"], r["bond_interaction_half_gaps"])
            require(key[0] in ("quiet", "strict") and r["encounters"] > 0, "Invalid encounter cell")
            rows.append([relation, *key, r["encounters"]])
            counts[key] += r["encounters"]
    direct = {(r["joint_contact"], r["site_interaction_gaps"], r["bond_interaction_half_gaps"]):
              r["encounters"] for r in values["all"]["joint_work_and_contact"]}
    require(counts == direct and sum(counts.values()) == values["all"]["comparisons"],
            "Partition does not reproduce the whole encounter ledger")
    return rows


def gather(root):
    data = root / "docs" / "LSS" / "data"
    def read(name):
        return pinned(data / name, PINS[name])
    manifest = json.loads(read("archive-index/manifest.json"))
    release = json.loads(read("encounter-interventions.json"))
    source = {"revision": REVISION, "input_sha256": PINS,
              "birth_columns": ["shape", "orientation", "original_bond_half_gaps", "held_site_gaps",
                                "held_bond_half_gaps", "count", "first_source", "partner"],
              "shape_codes": list(CLASSES),
              "encounter_columns": ["footprint_relation", "joint_service", "mixed_site_gaps",
                                    "mixed_bond_half_gaps", "count"]}
    for board in BOARDS:
        meeting_file = json.loads(gzip.decompress(read(f"encounters-{board}.json.gz")))
        meetings = [dict(zip(meeting_file["columns"], r, strict=True)) for r in meeting_file["rows"]]
        require(len(meetings) == release["boards"][board]["all"]["comparisons"], "Meeting census differs")
        source[board] = births(data, manifest, board, meetings)
        source[board]["meetings"] = encounters(release, board)
    example = release["boards"]["l202"]["cases"]["interacting_quiet_contact"]
    arms = []
    for arm in example["arms"]:
        added = removed = 0
        for event in arm["events"]:
            native = [word >> 4 for word in event["native_receipts"]]
            require(native[0] == native[1] and native[0] in (0, 1), "Reciprocal event differs")
            held = event["control_service"] == "strict"
            added += int(held and not native[0])
            removed += int(native[0] and not held)
        r = arm["readings"]
        require((added, removed) == (r["added_strict"], r["removed_strict"]) and r["contact_kind"] == 1,
                "Quiet-meeting event trace disagrees with the work ledger")
        arms.append([added, removed, r["bond_work_delta_half_gaps"]])
    require(arms[2][0] - arms[2][1] - (arms[0][0] - arms[0][1]) - (arms[1][0] - arms[1][1]) ==
            example["site_interaction_gaps"], "Reconstructed four-arm reading differs")
    source["quiet_example"] = {"meeting": [example["offset_a"], example["offset_b"]],
                               "partners": [example["partner_a"], example["partner_b"]],
                               "rank": example["contact_rank"], "held_A_B_both_added_removed_bond": arms}
    return source
