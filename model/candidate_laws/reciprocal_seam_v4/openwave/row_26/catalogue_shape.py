"""Match the six-holder experiment to pinned catalogue products, offline by default."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import struct

HERE = Path(__file__).resolve().parent
OUT = Path(__file__).with_suffix(".json")
MANIFEST = HERE.parent / "slice202/receipts/level202-r13952/manifest.json"
SOURCES = (
    "directory",
    "census",
    "energy_index",
    "collective",
    "collective-patterns",
    "collective-measures",
)
RER = (
    "gravity_index.json",
    "collective_index.json",
    "collective_dates.bin",
    "group_return.json",
    "group_returns.bin",
    "pair_return.json",
    "catalogue_volume.json",
    "dual_face.json",
)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(name):
    return json.loads((HERE / (name + ".json")).read_bytes())


def selection():
    """Return records in the larger-group index, independent of any colour test."""
    data = (HERE / "collective_dates.bin").read_bytes()
    magic, version, count, homes = struct.unpack_from("<4sIII", data)
    assert (magic, version) == (b"RGC1", 1) and len(data) == 16 + 14 * count + 6 * homes
    return struct.iter_unpack("<QHHBB", data[16 : 16 + 14 * count])


def collect(ldc):
    root = ldc / "docs/LSS/data/reciprocal_seam_v4"
    files = [root / (s + ".json") for s in SOURCES]
    directory, census, energy, groups, patterns, meters = docs = [
        json.loads(f.read_bytes()) for f in files
    ]
    pins = {f.name: digest(f) for f in files}
    rer = {k: digest(HERE / k) for k in RER}
    assert all(d["manifest_sha256"] == digest(MANIFEST) for d in docs)
    assert (
        energy["directory_sha256"] == census["index_sha256"] == pins["directory.json"]
    )
    assert all(pins[k] == v for k, v in meters["catalogue_sha256"].items())
    assert all(rer[k] == v for k, v in meters["source_sha256"].items())
    assert meters["counts"] == read("group_return")["counts"]
    assert census["rest_energy"]["value"] is energy["absolute_rest_energy"] is None
    assert patterns["labels"] == {"A": [2, -3], "B": [2, 0], "C": [0, -3], "D": [0, 0]}
    grouped = Counter((top, k) for _, top, k, _, _ in selection())
    census_sizes = groups["census"]["sizes"]
    six = {}
    for top in groups["topologies"]:
        idx = top["id"]
        rows = patterns["topologies"][str(idx)]
        for k, (count, letters, bits) in enumerate(rows, 1):
            assert grouped.pop((idx, k)) == count
            assert len(letters) == top["homes"] and len(bits) == 2 * len(top["quiet"])
            assert all(
                letters[i] + letters[j] in ("AD", "DA", "BC", "CB")
                for i, j in top["strict"]
            )
        if top["homes"] == 6:
            six[str(idx)] = top["count"]
    assert not grouped
    path = next(t for t in groups["topologies"] if t["id"] == 2)
    assert path["strict"] == [[0, 1], [2, 4], [3, 5]] and path["quiet"] == [
        [0, 2],
        [4, 5],
    ]
    marks = {
        b: [k for k, (_, _, s) in enumerate(patterns["topologies"]["2"], 1) if s == b]
        for b in ("0000", "1111")
    }
    return dict(
        manifest_sha256=digest(MANIFEST),
        ldc_sha256=pins,
        rer_sha256=rer,
        footprint_classes=len(directory["classes"]),
        footprints=sum(x["count"] for x in directory["classes"]),
        singles=sum(x["count"] for x in directory["classes"] if x["size"] == 1),
        strict=census["primary"]["strict"],
        by_repairs=census_sizes,
        six_home_topologies=six,
        path_pattern_ids=marks,
        labels=patterns["labels"],
        return_units=meters["units"],
        measured_rest_energy=energy["absolute_rest_energy"],
    )


def check(receipt):
    s = receipt["sources"]
    assert digest(MANIFEST) == s["manifest_sha256"]
    assert {k: digest(HERE / k) for k in RER} == s["rer_sha256"]
    primary, ci, gi, ret, pairs = (
        read(k)
        for k in (
            "catalogue_volume",
            "collective_index",
            "gravity_index",
            "group_return",
            "pair_return",
        )
    )
    assert all(
        x["manifest_sha256"] == s["manifest_sha256"] for x in (ci, gi, ret, pairs)
    )
    assert (
        ci["collective_sha256"]
        == pairs["inputs"]["collective.json"]
        == s["ldc_sha256"]["collective.json"]
    )
    assert gi["directory_sha256"] == s["ldc_sha256"]["directory.json"]
    assert (
        primary["sha256"]["slice202/receipts/level202-r13952/manifest.json"]
        == s["manifest_sha256"]
    )
    assert ret["catalogue_inputs"].items() <= s["ldc_sha256"].items()
    assert s["measured_rest_energy"] is None
    assert (
        ci["measured_gravitational_masses"] == gi["measured_gravitational_masses"] == 0
    )
    assert (
        primary["proper_volume"]
        is primary["gravitational_mass"]
        is ret["measured_rest_energy"]
        is None
    )
    assert sum(pairs["by_unlike_and_counts"].values()) == s["by_repairs"]["2"]
    assert gi["summary"]["shape"]["count"] == s["footprints"]
    classes = Counter()
    # The occupied colour apparatus has charge +1 in thirds on each of six sites.
    labels = {row[1] for row in s["labels"].values()}
    assert labels == {-3, 0}
    for _, top, k, n, flags in selection():
        classes[str(n)] += 1
        if n == 3:
            classes["six_top_" + str(top)] += 1
        if top == 2:
            for bits, ids in s["path_pattern_ids"].items():
                if k in ids:
                    assert not flags & 3
                    classes["path_" + bits] += 1
    for n, counts in ci["by_repairs"].items():
        assert classes[n] == s["by_repairs"][n] == counts["groups"]
    assert all(
        classes["six_top_" + i] == n for i, n in s["six_home_topologies"].items()
    )
    chart = read("dual_face")
    transfer = chart["fixed"]["012"]
    assert len({row["dual_volume2"] for row in transfer}) == 1
    assert [Fraction(row["transfer"]) > 0 for row in transfer] == [False, False, True]
    assert (
        Fraction(transfer[0]["transfer"]) < 0 and Fraction(transfer[1]["transfer"]) == 0
    )
    area = [
        Fraction(next(f["dual_area2"] for f in row["faces"] if f["face"] == "012"))
        for row in transfer
    ]
    assert area[0] > area[1] > area[2]
    return dict(
        six_home_path_flags={k: classes["path_" + k] for k in ("0000", "1111")},
        missing_colour_inventory=classes["3"] if 1 not in labels else None,
        three_home_issuers=primary["issuers_earlier_equal"],
        settings=len(primary["panels"]),
        control=dict(
            level=chart["chart"]["level"],
            holders=chart["chart"]["holders"],
            transfers=[row["transfer"] for row in transfer],
            dual_volume_squared=transfer[0]["dual_volume2"],
        ),
        matched_gravitational_masses=ci["measured_gravitational_masses"],
        gravitational_mass=primary["gravitational_mass"],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--ldc", type=Path, help="Recompute using a local Collider repository"
    )
    parser.add_argument(
        "--write", action="store_true", help="Rebuild the receipt, requires --ldc"
    )
    args = parser.parse_args()
    if args.write and not args.ldc:
        parser.error("--write needs --ldc")
    if args.write:
        doc = {"sources": collect(args.ldc)}
        doc["audit"] = check(doc)
        OUT.write_text(json.dumps(doc, indent=2) + "\n")
    else:
        doc = read("catalogue_shape")
        if args.ldc:
            assert collect(args.ldc) == doc["sources"]
        assert check(doc) == doc["audit"]
    print("Verified with Collider" if args.ldc else "Verified offline", doc["audit"])


if __name__ == "__main__":
    main()
