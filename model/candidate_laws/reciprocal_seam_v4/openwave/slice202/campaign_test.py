"""Check retained manifests, source bundles and guaranteed observer counts offline."""

import json
from itertools import pairwise

import pytest

from . import guide, pack, pack_spheres
from .depth import budgets, digest

HERE = pack.HERE
REC = HERE / "receipts"


def load(name):
    return json.loads((REC / name).read_bytes())


def test_triangle_counts():
    # From the middle of a path with a halo four steps away in either direction.
    counts = [1, 2, 2, 2]
    result = budgets(counts, range(4))
    assert [x["receivers"] for x in result["threshold_counts"]] == [7, 5, 3, 1]
    assert result["summed_productive_lower_bound"] == 9
    assert result["maximizer"] == 2
    with pytest.raises(ValueError):
        budgets([1, 0, 3])


def test_stored_route():
    g = load("../guide.json")
    assert g["manifest_sha256"] == guide.PIN
    assert all(a != b for a, b in pairwise(g["source_offsets"]))
    assert guide.schedule(g["source_offsets"], g["priorities"]) == g["schedule"]
    assert g["schedule"]["certified_local_counts"] == 2233


def test_history():
    d = load("../depth.json")
    assert (
        digest(REC / "level202-r13952/manifest.json")
        == d["manifest_sha256"]
        == guide.PIN
    )
    assert digest(REC / "journals/histories.json") == d["histories_sha256"]
    assert (
        digest(REC / "level202-r13952/level202-central.json")
        == d["central_receipt_sha256"]
    )
    assert {r["journal_sha256"] for r in d["records"]} == {
        r["journal_sha256"] for r in load("journals/histories.json")["records"]
    }
    a = load("central-check.json")
    assert a["shared_earlier_prefix"]["origins"] == 91149110
    assert a["decoded_origins"] == 284099809
    assert a["first_halo_version"] == 13953 and not a["closure_certified"]
    for name, h in load("reports/complete.json")["reports"].items():
        assert digest(REC / "reports" / name) == h
    for name, h in load("release.json")["files"].items():
        if name.endswith(".json"):
            assert digest(HERE / name) == h


def test_spheres(tmp_path):
    assert (
        pack.pack(tmp_path / "patch.tgz")
        == load("level202-r13952/registration.json")["bundle_sha256"]
    )
    bundle = pack_spheres.pack(tmp_path / "spheres.tgz")
    for level, ref in load("../spheres_reference.json").items():
        prefix = f"level{level}/"
        m = load(prefix + "manifest.json")
        assert m["worker_sha256"] == bundle
        assert m["reference_manifest_sha256"] == ref["manifest_sha256"]
        b, c = ref["base"], ref["central"]
        assert m["owners"] == 20 * 4 ** int(level) == b["owners"]
        assert (
            m["seal_version"]
            == c["seal_version"]
            == m["journal"]["last_exact_version"] + 1
        )
        assert m["journal"]["first_halo_version"] is None
        assert m["journal"]["complete_graph_census"] == c["complete_graph_census"]
        assert m["raw_origin_rows_sha256"] == c["raw_origin_rows_sha256"]
        assert m["journal"]["origin_count"] == c["origin_count"]
        expected = {
            **b["geometry_sha256"],
            "rows.u8": b["rows_sha256"],
            "electric.i8": b["electric_sha256"],
        }
        for k, h in expected.items():
            assert m["files"][prefix + "material/" + k]["sha256"] == h
        assert (
            m["files"][prefix + f"level{level}-observer0-journal.npz"]["sha256"]
            == c["journal_file_sha256"]
        )


def test_gateway_inputs_and_conservation():
    audit = load("gateways.json")
    run = load("level202-r13952/manifest.json")
    assert audit["reader_sha256"] == digest(pack.BASE / "cloud/verify_slice_graph.py")
    assert len(audit["native_inputs_sha256"]) == 10
    for k, v in audit["native_inputs_sha256"].items():
        assert run["files"]["level202-r13952/material/" + k]["sha256"] == v
    c = audit["counts"]
    assert c["owner_charge_budgets"] == run["owners"] == c["buffered_owners"]
    assert c["reporting_owners"] == run["reporting_owners"]
    assert (
        c["undirected_present_seams"] * 2
        == c["present_peer_ends"]
        == 3 * run["owners"] - c["exterior_halo_stubs"]
    )
    assert c["undirected_present_seams"] == sum(
        c[x + "_seams"] for x in ("quiet", "strict", "abstained")
    )
    for k, n in load("level202-r13952/material/electric-summary.json")[
        "counts"
    ].items():
        assert c[k] == n
