"""Tiny receipt comparisons, including a withheld origin and corruption controls."""

import json
from pathlib import Path

import numpy as np
import pytest

from . import census


def fixture():
    data = {
        k: np.zeros((4, w) if w > 1 else 4, dt) for k, (dt, w) in census.LAYOUT.items()
    }
    keys, core, r, graph, rev, _, e = data.values()
    keys[:] = [11, 19, 20, 26]
    core[:] = 1
    r[:, 0] = [2, 0, 0, 1]
    r[:, 1] = [1, 1, 0, 1]
    r[:2, 2] = 2
    r[:, 47] = 1
    for s in range(3):
        graph[0, s] = s + 1
        graph[s + 1, 0] = 0
        rev[s + 1, 0] = s
        r[0, 8 + 2 * s] = r[s + 1, 8] = s + 1
    r[:, 7] = [7, 1, 1, 1]
    r[0, 4:7] = [18, 1, 5]
    r[1:, 4] = [24, 4, 5]
    e[0, 5:7] = [-3, -3]
    r[0, 22:24] = [1, 2]
    r[0, 34:37] = [2, 1, 0]
    r[3, 37] = 18
    e[0, 7] = 2
    return data


def test_zero_quiet_and_changed():
    data = fixture()
    arr = np.array([14, 16, 20, -1])
    a = census.compare(data, arr)
    assert a["counts"]["strict"] == a["counts"]["quiet"] == 1
    assert a["counts"]["journal_first_both"] == a["counts"]["third_z_lower"] == 1
    assert a["counts"]["third_receipts_all_homes_in_journal"] == 0
    assert a["examples"]["lower"]["receiver"]["arrival_version"] is None
    assert (
        a["examples"]["quiet"]["outward_thirds"]
        == a["examples"]["zero"]["outward_thirds"]
    )
    e = data["electric.i8"]
    e[:2, 0] = [3, -3]
    e[:2, 6] = [0, -3]
    assert census.compare(data, arr)["counts"]["journal_nonzero_strict"] == 1
    e[1, 0] = 3
    with pytest.raises(ValueError, match="opposite electric"):
        census.compare(data, arr)


def test_copies_fail_closed():
    data = fixture()
    data["rows.u8"][3, 37] = 17
    with pytest.raises(ValueError, match="terminal copies"):
        census.compare(data, np.array([14, 16, 20, -1]))


def test_streamed_journal(monkeypatch, tmp_path):
    monkeypatch.setattr(census, "BLOCK", 2)
    keys, core, rows, *_ = fixture().values()
    path = tmp_path / "central.npz"
    np.savez_compressed(
        path,
        offset_delta=np.array([11, 8, 1], "<u8"),
        version_delta=np.array([0, 1, 0], "<i4"),
        port_and_load=np.array([14, 0, 4], "u1"),
    )
    receipt = dict(
        origin_count=3,
        last_exact_version=1,
        observer_native_address="111",
        key_offset_base="100",
        load_counts=[2, 0, 1],
        ingress_counts_slots_0_1_2_self=[1, 1, 0, 1],
    )
    np.testing.assert_array_equal(
        census.journal(path, receipt, keys, core, rows), [14, 16, 20, -1]
    )
    rows[1, 0] = 1
    with pytest.raises(ValueError, match="initial home"):
        census.journal(path, receipt, keys, core, rows)


def test_receipt():
    r = json.loads(Path(__file__).with_name("census_2582.json").read_bytes())
    assert (
        r["manifest_sha256"]
        == "51ae4864b4f0fc8c6ad85a5cbd39d03dea83904c1167f4027500914d001621f1"
    )
    c = r["counts"]
    for k in ("", "journal_"):
        assert c[k + "opposite_homes"] == c[k + "strict"] + c[k + "quiet"]
        assert c[k + "first_both"] <= c[k + "strict"]
    assert c["journal_nonzero_strict"] == 208293
    assert (
        c["core_strict_halves"]
        == 2 * c["strict"] + c["core_halves_with_partner_outside"]
    )


@pytest.mark.parametrize(
    "radius,manifest,complete,additional_halves,deliveries,additional_thirds",
    [
        (
            2582,
            "51ae4864b4f0fc8c6ad85a5cbd39d03dea83904c1167f4027500914d001621f1",
            427361,
            1595,
            54765,
            48,
        ),
        (
            7904,
            "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac",
            4007686,
            4569,
            514581,
            231,
        ),
    ],
)
def test_collider_boundary(
    radius, manifest, complete, additional_halves, deliveries, additional_thirds
):
    # LDC docs/LSS/data/discovery/nested-catalogues.json, SHA-256 in census.md.
    r = json.loads(Path(__file__).with_name(f"census_{radius}.json").read_bytes())
    c = r["counts"]
    assert r["manifest_sha256"] == manifest
    assert c["core_strict_halves"] == 2 * complete + additional_halves
    assert c["third_receipts"] == deliveries + additional_thirds
    assert (
        c["core_strict_halves"]
        == 2 * c["strict"] + c["core_halves_with_partner_outside"]
    )
    assert c["journal_first_both"] <= c["journal_strict"] <= c["strict"]
    assert c["journal_opposite_homes"] == c["journal_strict"] + c["journal_quiet"]
    for tag in ("quiet", "zero", "transfer"):
        ex = r["examples"][tag]
        a, b = ex["double"], ex["vacancy"]
        assert abs(a["arrival_version"] - b["arrival_version"]) <= 1
        assert ex["outward_thirds"] == ([3, -3] if tag == "transfer" else [0, 0])
        assert (ex["primary_bytes"] == [18, 24]) == (tag != "quiet")
    for tag in ("lower", "upper"):
        third = r["examples"][tag]
        assert third["source_corrected"] & 1 == int(tag == "upper")
        assert third["incoming"] == 16 + 2 * (third["source_raw"] & 1) + (
            third["source_corrected"] & 1
        )


def test_predicted_frontier():
    from . import census_frontier as f

    ref = f.REF
    old = json.loads(
        (
            Path(__file__).resolve().parents[3]
            / "reciprocal_seam/cosmology/defects.json"
        ).read_bytes()
    )
    run = next(a for a in old["runs"] if a["run"] == ref["run"])
    assert run["manifest_sha256"] == ref["manifest_sha256"]
    counts = run["origin_groups_by_ingress_0_1_2_self"]
    strict = ref["counts"]["journal_strict"]
    charged = sum(a["formed_half_negative_e"] for a in counts) - strict
    neutral = sum(a["formed_half_neutral"] for a in counts) - strict
    assert (charged, neutral) == (485, 496)
    data = json.loads((f.HERE / "census_targets.json").read_bytes())
    targets = np.asarray(data["targets"])
    assert targets.shape == (charged + neutral, 9)
    assert len(np.unique(targets[:, [0, 4]])) == 2 * len(targets)
    assert np.all((targets[:, 1] % 4) + targets[:, 5] == 2)
    assert np.all(targets[:, 3] + targets[:, 7] == -3)
    assert (targets[:, 7] == -3).sum() == neutral
    assert data["old_strict_at_last"] == len(targets) + sum(
        data["old_partner_versions"].values()
    )


def test_wrong_version_and_load():
    from . import census_frontier as f

    rows = np.array([[11, 2, 1, 0, 23, 0, 2, -3, 0]])
    good = np.array([[7904, 2], [7905, 4]])
    assert f.assess(rows, good, 7904)["verified"] == 1
    with pytest.raises(ValueError, match="wrong partner arrival"):
        f.assess(rows, np.array([[7904, 2], [7906, 4]]), 7904)
    with pytest.raises(ValueError, match="partner home mismatch"):
        f.assess(rows, np.array([[7904, 2], [7905, 6]]), 7904)


def test_suppliers_and_same_counts_control():
    from . import census_slots as s

    d = json.loads((s.f.HERE / "census_slots.json").read_bytes())
    targets = json.loads(s.TARGETS.read_bytes())["targets"]
    assert d["targets_sha256"] == s.f.digest(s.TARGETS) == s.PIN
    assert sum(d["held_slots"]) == len(d["held"]) == 981
    for t, (k, slot, parents) in zip(targets, d["held"], strict=True):
        assert k == t[4]
        assert [t[0], t[1] // 4] in parents
        assert slot == min(v for _, v in parents)
    # Both histograms survive switching two recipients' suppliers.
    a = np.array([[10, 0], [11, 4]])
    b = np.array([[10, 4], [11, 0]])
    left, right = s.signature(a), s.signature(b)
    assert left["ingress"] == right["ingress"] and left["loads"] == right["loads"]
    assert left["offset_code_u64_sha256"] != right["offset_code_u64_sha256"]
    bad = {**d, "entire_next_version": left}
    with pytest.raises(ValueError, match="digest or counts"):
        s.check(bad, b)


def test_enlarged_arrival_verification():
    from . import census_slots as s

    path = s.f.HERE
    data = json.loads((path / "census_13952.json").read_bytes())
    specific = json.loads((path / "census_verified.json").read_bytes())
    entire = json.loads((path / "census_slots_verified.json").read_bytes())
    prediction = json.loads((path / "census_slots.json").read_bytes())
    assert specific["target_file_sha256"] == s.f.digest(s.TARGETS) == s.PIN
    assert (
        entire["forecast_sha256"]
        == s.f.digest(path / "census_slots.json")
        == "b639f1c78349aa93cf8c802a9df62feb631703aa0d99a0d685c6a74cca75da56"
    )
    assert specific["verified"] == entire["verified"] == specific["ingress_same"] == 981
    assert specific["ingress_slots"] == entire["held_slots"] == prediction["held_slots"]
    assert specific["target_loads"] == [512, 0, 469]
    assert (
        specific["target_version"]
        == entire["version"]
        == prediction["expected_version"]
        == 7905
    )
    assert entire["entire_next_version"] == prediction["entire_next_version"]
    assert entire["entire_next_version"]["count"] == 23110
    assert data["journal_origins"] == 284099809
    assert (
        data["last_exact_version"]
        == specific["last_exact_version"]
        == entire["final_version"]
        == 13952
    )
    for verified in (specific, entire):
        assert (
            verified["journal_sha256"]
            == data["inputs_sha256"]["level202-central-journal.npz"]
        )
        assert (
            verified["central_receipt_sha256"]
            == data["inputs_sha256"]["level202-central.json"]
        )
    for key in ("central_observer", "seed", "supplier_offsets_by_native_slot"):
        assert specific[key] == data[key] == s.f.REF[key]
    for k in ("", "journal_"):
        c = data["counts"]
        assert c[k + "opposite_homes"] == c[k + "strict"] + c[k + "quiet"]
        assert c[k + "first_both"] <= c[k + "strict"]
    assert (
        c["core_strict_halves"]
        == 2 * c["strict"] + c["core_halves_with_partner_outside"]
    )

    assert (
        data["manifest_sha256"]
        == "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
    )
    assert (
        s.f.digest(path / "census_13952.json")
        == "377390ce111f13a9b758876d088f5c5915105320210db303b457ea71106f46b4"
    )
    x = data["examples"]
    assert x["lower"]["source"] == x["transfer"]["double"]
    assert x["lower"]["partner"] == x["transfer"]["vacancy"]
    assert x["lower"]["incoming"] == 16
    assert x["zero"]["primary_bytes"] == x["transfer"]["primary_bytes"] == [18, 24]
    assert x["zero"]["outward_thirds"] == x["quiet"]["outward_thirds"] == [0, 0]
    assert x["transfer"]["outward_thirds"] == [3, -3]
