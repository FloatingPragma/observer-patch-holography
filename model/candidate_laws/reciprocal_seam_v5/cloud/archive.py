"""Allow only contracted scientific objects, with independent layout checks."""

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RECEIPTS = HERE / "receipts"
JOB = "20261216-v5-r13952-02"
LAW = "reciprocal_seam_v5"
RELEASE = "20261216-recorded-seam-v5"
INPUTS = "382ade89f902178a115ac10325c33ff948a928d1f82d504456b8a4a156650f2e"
BUNDLE = "551c2eae59cccec8e00638dae5b987b73092215375c99fbe2c125148dc15e1c7"
SLICE = "level202-r13952"
ORDER = ["level1", "level2", "level3", "level4", "level8", "level10", SLICE]
HOME = 1597151118
OBSERVERS = (
    HOME,
    1597151106,
    1597151119,
    1597151113,
    1565594273,
    1565594284,
    1565594275,
)
GROUPS = (
    "strict_electric",
    "strict_silent",
    "tie_exchange",
    "tie_stay",
    "quiet",
    "abstain",
)
PREFIX = f"local-replays/joined-law/{JOB}/observations/"
HOST = "https://dovybzrnzxfo1.cloudfront.net/" + PREFIX


def read_verified(name, pin, root=RECEIPTS):
    data = (root / name).read_bytes()
    assert hashlib.sha256(data).hexdigest() == pin, name
    return json.loads(data)


def check(name, record, plan):
    assert __debug__ and name in ORDER
    ref = plan["preparation"][name]
    assert record["schema"] == "oph.seam-v5.sharp.v1"
    for key, value in (
        ("job", JOB),
        ("release", RELEASE),
        ("law", LAW),
        ("run", name),
        ("shot", 0),
        ("passes", 1),
        ("bundle_sha256", BUNDLE),
    ):
        assert record[key] == value, (name, key)
    for key in ("level", "owners", "seed", "reference_manifest_sha256"):
        assert record[key] == ref[key]
    for file in ("primary", "catalogue"):
        assert record[file + "_sha256"] == plan["sources"][file + ".cpp"]
    large = name == SLICE
    journal = record["journal"]
    n = record["owners"]
    s = record["summary"]
    assert s["owners"] == n and s["core"] == record["reporting_owners"] == (
        292008385 if large else n
    )
    group = s["group_counts"]
    assert set(group) == set(GROUPS)
    assert (
        s["offers"]
        == sum(group.values())
        == s["strict"] + s["ties"] + s["quiet"] + s["abstained"]
    )
    assert 2 * s["offers"] + s["crossing"] == 3 * s["core"]
    assert s["strict"] == group["strict_electric"] + group["strict_silent"]
    assert s["ties"] == group["tie_exchange"] + group["tie_stay"]
    assert s["abstained"] == group["abstain"] and s["quiet"] == group["quiet"]
    prefix = name + "/"
    tag = "level202-central" if large else name + "-observer0"
    expected = {
        "material/summary.json",
        "material/electric-summary.json",
        "catalogue/counts.json",
        tag + ".json",
        tag + "-journal.npz",
        tag + "-route.txt.gz",
    }
    sizes = {
        "material/rows.u8": 48 * n,
        "material/visits.u8": 12 * n,
        "material/electric.i8": 8 * n,
        "catalogue/footprints.bin": 40 * s["footprint_edges"],
        "catalogue/formations.bin": 32
        * (s["complete_footprints"] + s["rim_footprints"]),
    }
    for g, value in group.items():
        assert type(value) is int and 0 <= value <= s["offers"]
        if value:
            sizes[f"catalogue/{g}.bin"] = 24 * value
    files = record["files"]
    for filename, meta in ref["wiring"].items():
        key = "material/" + filename
        sizes[key] = meta["bytes"]
        assert files[prefix + key]["sha256"] == meta["sha256"]
    expected.update(sizes)
    for filename, length in sizes.items():
        assert prefix + filename in files, f"Missing {prefix}{filename}"
        assert files[prefix + filename]["bytes"] == length, filename
    if large:
        expected.update(
            {
                "catalogue/central.json",
                "journals/histories.json",
                "journals/exchanges.json",
            }
        )
        expected.update(
            f"journals/{k}.{t}" for k in OBSERVERS for t in ("npz", "tsv.gz")
        )
        assert journal["observer_key"] == HOME
        assert (journal["first_halo_version"], journal["last_exact_version"]) == (
            13953,
            13952,
        )
        assert journal["origin_count"] == 284099809
    if "first_receipts_raw_sha256" in ref:
        expected.add(name + f"-seed{record['seed']}.npz")
        assert journal["all_observers"]["receivers"] == n
        assert (
            journal["all_observers"]["memberships"]
            == journal["complete_graph_census"]["implied_origin_memberships"]
        )
    else:
        assert journal["raw_origin_rows_sha256"] == ref["raw_origin_rows_sha256"]
    assert journal["closed_journal"] == (not large)
    assert (
        files[prefix + tag + "-journal.npz"]["sha256"] == journal["journal_file_sha256"]
    )
    assert files[prefix + tag + "-route.txt.gz"]["sha256"] == journal["route_sha256"]
    assert set(files) == {prefix + p for p in expected}, (
        name,
        sorted(set(files) ^ {prefix + p for p in expected}),
    )
    assert all(
        v["bytes"] > 0 and len(bytes.fromhex(v["sha256"])) == 32 for v in files.values()
    )
    return files
