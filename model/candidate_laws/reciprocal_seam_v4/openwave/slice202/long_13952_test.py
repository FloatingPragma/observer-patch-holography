"""Check the observed prefix, all matched triples and the release detector offline."""

from collections import Counter
from hashlib import sha256
import json

from model.candidate_laws.reciprocal_seam_v4.openwave.slice202 import (
    long,
    follow_test,
    calibrate,
)
from model.candidate_laws.reciprocal_seam_v4.runner import check


def test_extension():
    root = long.HERE / "receipts"
    reports = root / "reports"
    manifest = root / "level202-r13952/manifest.json"
    digest = sha256(manifest.read_bytes()).hexdigest()
    assert digest == "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
    meta = json.loads(manifest.read_bytes())
    assert not meta["closure_certified"] and meta["origin_count"] == 284099809
    summary = json.loads((reports / "complete.json").read_bytes())
    assert summary["manifest_sha256"] == digest
    arrival = reports / "arrival.json"
    prefix = reports / "follow.json"
    for path in [arrival, prefix]:
        assert sha256(path.read_bytes()).hexdigest() == summary["reports"][path.name]
    follow_test.verify_arrivals(arrival)
    for case in json.loads(prefix.read_bytes())["cases"]:
        follow_test.verify(case)
    trials = long.read(arrival, prefix=prefix)
    check(trials, json.loads((long.HERE / "long_13952.json").read_bytes()))
    assert trials["manifest_sha256"] == digest
    assert (
        trials["journal_sha256"]
        == meta["files"]["level202-r13952/level202-central-journal.npz"]["sha256"]
    )
    assert trials["journal_horizon"] == trials["local_horizon"] == 13952
    x = trials["examples"]
    assert len(x) == 39 and len({i for a in x for i in a["owners"]}) == 117
    assert Counter(a["group"] for a in x) == dict(
        catalogue=11, interior=8, beyond=8, prefix=12
    )
    assert Counter(a["group"] for a in x if a["booked"] == [3, -3]) == dict(
        catalogue=4, interior=5, beyond=2, prefix=9
    )
    earlier = json.loads((long.HERE / "long.json").read_bytes())
    for a, b in zip(x[:19], earlier["examples"], strict=True):
        for k in b:
            if k != "source_sha256":
                assert a[k] == b[k]
    for a in x[19:]:
        assert max(a["owners"]) < 1359216640
        assert all(9180 <= v <= 9582 and slot == 0 for v, slot, _ in a["arrival"])
    check(trials["panels"], earlier["panels"])


def test_waits():
    names = ("long.json", "complete_clock.json", "long_13952.json")
    data = calibrate.read([long.HERE / n for n in names])
    check(data, json.loads((long.HERE / "calibrate.json").read_bytes()))
    assert [len(x["cases"]) for x in data["matched"]] == [5, 11, 9]
