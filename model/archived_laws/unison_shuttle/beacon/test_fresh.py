"""The blind case keeps the existing fit and the separate two-copy survey."""

from hashlib import sha256
import json

from ..transit import surveys
from . import early, fresh
from .test_front import check_losses


def test_before_settlement_and_seals():
    root = fresh.HERE / "fresh_l3"
    manifest = (root / "manifest.json").read_bytes()
    info = json.loads(manifest)
    assert info["frozen"] == fresh.pins()
    assert list(info["cases"]) == [fresh.KEY]
    assert all(key != fresh.KEY for key, _ in surveys.ARCHIVES)
    case = info["cases"][fresh.KEY]
    assert (case["writes"], case["strict"]) == (4905, 183)
    data = json.loads((fresh.HERE / "fresh.json").read_bytes())
    assert (
        data["manifest"]
        == sha256(manifest).hexdigest()
        == ("b845571cee7f1889b1c576ad10a75997a2070d0c55967b01b115915b888b1f7b")
    )
    a, b = json.loads((root / "receipts.json").read_bytes())[fresh.KEY]
    assert (
        a["active_sha256"]
        == b["active_sha256"]
        == ("266a4a6e114e9571da52308982c7e8c6d3007e3466abf447f20102203aab6f48")
    )
    assert a["local_sha256"] != b["local_sha256"]
    for r, who, seal in ((a, 0, 4953), (b, 1279, 4949)):
        assert (r["receiver"], r["last_repair"]) == (who, case["writes"])
        assert r["seal"] == r["last_receipt"] + 1 == seal


def test_fresh_decisions():
    data = json.loads((fresh.HERE / "fresh.json").read_bytes())
    assert data["label"] == 2 and data["pair"] == [664, 688]
    assert data["loads"] == [1, 2, 2, 1]
    assert len(data["rows"]) == 100
    for row in data["rows"]:
        assert row["resolved"] == early.success(row)
        if isinstance(row["ring"], str):
            assert not row["resolved"]
    for instrument in ("electric", "loop"):
        assert [
            row["window"]
            for row in data["rows"]
            if row["instrument"] == instrument and row["ring"] == 12 and row["resolved"]
        ] == [[33, 64]]
        section = data[instrument + "_profile"]
        assert section["gap"] < 0.1
        check_losses(section)
        for test in section["tests"]:
            beats_time = instrument == "loop" and test["a"] == "time"
            assert test["result"] == (-1 if beats_time else 0)
