"""Check every published manifest without cloud credentials or mounted arrays."""

import json
from copy import deepcopy
from hashlib import sha256

import pytest

from .archive import (
    INPUTS,
    JOB,
    LAW,
    ORDER,
    RECEIPTS,
    RELEASE,
    SLICE,
    check,
    read_verified,
)
from .records import receipt

CAMPAIGN_SHA256 = "444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b"


def chain():
    plan = read_verified("inputs.json", INPUTS)
    campaign = read_verified("campaign.json", CAMPAIGN_SHA256)
    assert (campaign["job"], campaign["law"], campaign["release"]) == (
        JOB,
        LAW,
        RELEASE,
    )
    assert campaign["inputs"]["sha256"] == INPUTS
    assert list(campaign["runs"]) == ORDER
    return plan, campaign


@pytest.mark.parametrize("name", ORDER)
def test_archive_chain(name):
    plan, campaign = chain()
    spec = campaign["runs"][name]
    assert spec["manifest"] == name + "/manifest.json"
    doc = read_verified(spec["manifest"], spec["sha256"])
    files = check(name, doc, plan)
    receipt(name, doc)
    assert spec["files"] == len(files)
    assert spec["data_bytes"] == sum(f["bytes"] for f in files.values())
    root = RECEIPTS / name
    assert sha256((root / "manifest.json").read_bytes()).hexdigest() == spec["sha256"]
    assert json.loads((root / "manifest.json").read_bytes()) == doc
    if name in ORDER[:4]:
        assert doc["summary"]["strict"] == [2, 10, 44, 183][doc["level"] - 1]
        assert doc["summary"]["residual_strict"] == [3, 9, 26, 100][doc["level"] - 1]


@pytest.mark.parametrize(
    "bad",
    [
        "parent",
        "other-law",
        "truncated",
        "omission",
        "halo",
        "log",
        "false-total",
        "receipt",
    ],
)
def test_refuse_inconsistent_release(bad):
    plan, campaign = chain()
    entry = campaign["runs"][SLICE]
    doc = deepcopy(read_verified(entry["manifest"], entry["sha256"]))
    table = doc["files"]
    if bad == "parent":
        doc["primary_sha256"] = "0" * 64
    elif bad == "other-law":
        doc["law"] = "reciprocal_seam_v4"
    elif bad == "truncated":
        table[SLICE + "/material/rows.u8"]["bytes"] -= 1
    elif bad == "omission":
        del table[SLICE + "/catalogue/quiet.bin"]
    elif bad == "halo":
        doc["journal"]["first_halo_version"] += 1
    elif bad == "log":
        table[SLICE + "/logs/debug.json"] = {"bytes": 2, "sha256": "0" * 64}
    elif bad == "false-total":
        doc["summary"]["strict"] += 1
    else:
        doc["journal"]["raw_origin_rows_sha256"] = "0" * 64
    with pytest.raises(AssertionError):
        check(SLICE, doc, plan)
