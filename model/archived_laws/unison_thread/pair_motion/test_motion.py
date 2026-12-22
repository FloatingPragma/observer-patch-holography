"""Both clocks, each steering comparison and exact finite entropy slopes."""

from collections import Counter
from fractions import Fraction
from math import log, prod
import json

import numpy as np
import pytest

from . import audit, forecast, packet, read, settle, stock


def expected(name):
    return json.loads((settle.HERE / (name + ".json")).read_bytes())


def compare(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in b:
            compare(a[k], b[k])
    elif isinstance(a, list):
        for x, y in zip(a, b, strict=True):
            compare(x, y)
    elif isinstance(a, float):
        assert a == pytest.approx(b, abs=1e-10, rel=1e-10)
    else:
        assert a == b


def test_selection_cannot_use_the_release(monkeypatch):
    before = packet.read("free")

    def only_first(section, answer=False):
        assert section == "free" and not answer
        return before

    monkeypatch.setattr(packet, "read", only_first)
    out = forecast.report()
    assert out == expected("forecast")
    assert out["selected"] == {"1": 1591014, "-1": 1591006}


def test_disturb_order_and_offer():
    key = "1591014_1_pp"
    start = packet.read("free")[key]
    plan = forecast.directions(start)
    reply = packet.read("free", True)[key]
    h = settle.HOMES[0]
    e = forecast.rank(h, plan[0]["order"][0])
    read.departure(start, reply, plan)
    reply["lo"][e], reply["hi"][e] = reply["hi"][e], reply["lo"][e]
    with pytest.raises(ValueError, match="bad split"):
        read.departure(start, reply, plan)
    start["close"][e] = start["close"][forecast.rank(h, plan[0]["order"][1])] = 0
    with pytest.raises(ValueError, match="ambiguous rank"):
        forecast.directions(start)


def test_complete_predictions_and_reversed_controls():
    panels = read.report()
    compare(json.loads(json.dumps(panels)), expected("results"))
    panels["reverse"] = read.read("reverse")
    compare(json.loads(json.dumps(panels["reverse"])), expected("reverse"))
    assert sum(x["active_writes"] for x in panels.values()) == 45820
    assert sum(x["matched_quartets"] for x in panels.values()) == 304
    for k, panel in panels.items():
        for q, row in panel["summary"].items():
            cost = np.array([row["cost"][arm] for arm in settle.ARMS])
            change = np.array([-1, 1, 1, -1]) @ cost / 4
            np.testing.assert_allclose(change[2:], 0.0264244308689, atol=1e-10)
            count = row["contrast"][1][2] * 128
            assert count == {"free": 0, "all": 6, "reverse": int(q == "-1")}[k]
    other = expected("audit")
    del other["custody"]
    compare(json.loads(json.dumps(audit.report())), other)


def test_stock_matches_direct_counts_and_lean():
    panels = stock.report()
    compare(json.loads(json.dumps(panels)), expected("stock"))
    proof = (settle.HERE / "Balance.lean").read_text()
    for k in ("all", "reverse"):
        meta = json.loads((packet.VIEW / k / "manifest.json").read_bytes())
        for q in (1, -1):
            hist = {1: Counter(), -1: Counter()}
            for key, (seed, charge, arm, _) in settle.book(k).items():
                if charge != q:
                    continue
                label = f"{seed}_{q}"
                seals = meta["cases"][key]["seals"]
                assert [s["receiver"] for s in seals] == [0, 79, 47, 11]
                (t,) = {s["seal"] for s in seals}
                hist[1 if arm[0] != arm[1] else -1][t] += 1
            clock = panels["panels"][label]["clock"]
            n = hist[1] + hist[-1]
            ratio = Fraction(
                prod(n[t] for t in hist[1].elements()),
                prod(n[t] for t in hist[-1].elements()),
            )
            assert ratio == Fraction(clock["numerator"], clock["denominator"])
            if label.startswith("1591014"):
                assert f"Real.log {ratio.numerator}" in proof
                assert f"Real.log {ratio.denominator}" in proof

            def entropy(z):
                p = [(n[t] + z * (hist[1][t] - hist[-1][t])) / 256 for t in n]
                return -sum(w * log(w) for w in p)

            slope = (entropy(1e-5) - entropy(-1e-5)) / 2e-5
            assert abs(slope - clock["dS"]) < 1e-8
            assert clock["dK"] == -clock["dS"]
            assert panels["panels"][label]["destinations"]["dS"] == 0


def test_incomplete_reference_fails():
    with pytest.raises(ValueError, match="incomplete reference"):
        stock.census([(1, 2)] * 127 + [(-1, 3)] * 129)


def test_ballot_contrast_and_exact_lean_input():
    import re
    from . import ballot

    actual = ballot.report()
    compare(json.loads(json.dumps(actual)), expected("ballot"))
    assert actual["changed_first"] == actual["changed_gain_on_two"] == 0
    assert actual["changed_seal"] == 200
    assert actual["clock"]["dS"] > 0.1
    assert actual["destinations"]["dS"] == 0
    proof = (settle.HERE / "Balance.lean").read_text()
    rows = re.findall(
        r"\((\d+), (\d+), (\d+)\)", proof.split("def readings")[1].split("abbrev I")[0]
    )
    assert rows == [
        (str(t), str((n + r) // 2), str((n - r) // 2))
        for t, n, r in actual["clock"]["bins"]
    ]
    audit_data = expected("ballot_audit")
    assert audit_data["dMean"] == actual["dMean"]
    assert audit_data["reference_sha256"] == settle.digest(settle.HERE / "ballot.json")
