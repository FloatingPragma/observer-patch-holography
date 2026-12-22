"""Replay consent, locality, detector, path timing and wrong-address controls."""

import json

import numpy as np
import pytest
from scipy.stats import norm

from . import read, detect, packet, return_packet
from .run import BASE, CASES, HERE


def compare(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in a:
            compare(a[k], b[k])
    elif isinstance(a, list):
        for x, y in zip(a, b, strict=True):
            compare(x, y)
    elif isinstance(a, float):
        np.testing.assert_allclose(a, b, rtol=1.0e-12, atol=1.0e-13)
    else:
        assert a == b


def test_front():
    result = read.read()
    compare(result, json.loads((HERE / "arrival.json").read_bytes()))
    base, cases = packet.load()
    extra, back = return_packet.load()
    for k, (write, h, j, deadline) in CASES.items():
        group = cases[BASE + "-" + k]
        assert group["swaps"] == [[write, h, j]]
        assert group["writes"] == len(base[k]["alo"]) >= deadline
        col = "b" if h else "a"
        code = base["base"][col + "word"][write - 1]
        moving = np.flatnonzero(np.isin(code, [12, 28, 52, 68]))
        chosen = moving[0] if len(moving) else 0
        assert base["base"][col + "lab"][write - 1, chosen] == j
        assert result[k]["changed_local_opening"] != 0
        remote = "a" if h else "b"
        for component in ("lab", "word", "lo", "hi", "rate", "close", "hand"):
            key = remote + component
            np.testing.assert_array_equal(
                base["base"][key][:deadline], base[k][key][:deadline]
            )
    for k, group in {**cases, **back}.items():
        assert group["strict"] == 183
        x, y = group["seals"]
        assert x["active_sha256"] == y["active_sha256"]
        assert (x["receiver"], y["receiver"]) == (0, 1279)
        assert x["last_repair"] == y["last_repair"] == group["writes"]
    for k in ("a6", "a8", "b110", "a101", "blank"):
        assert result[k]["front"] is None
        assert result[k]["changed_homes"][:3] == [0] * 3
    for k, ref in (("blank", "b109"), ("reply", "base")):
        for prefix in "ab":
            for kind in ("word", "lab", "hand", "lo", "hi", "close", "rate"):
                key = prefix + kind
                np.testing.assert_array_equal(base[ref][key][:173], extra[k][key][:173])


def test_gated_comparison():
    data, _ = packet.load()
    data.update(return_packet.load()[0])

    def read_word(name, prefix, label, partner):
        row = data[name]
        (slot,) = np.flatnonzero(row[prefix + "lab"][label - 1] == partner)
        return int(row[prefix + "word"][label - 1, slot])

    for k, expected in dict(
        base=[68, 30, 28, 52],
        b109=[70, 40, 40, 40],
        reply=[68, 30, 30, 40],
        blank=[70, 40, 40, 40],
    ).items():
        assert [
            read_word(k, *args)
            for args in [
                ("b", 110, 1276),
                ("a", 173, 256),
                ("a", 174, 256),
                ("b", 254, 1277),
            ]
        ] == expected
    assert data["reply"]["changed"][1, 1279] == 254
    assert data["b109"]["changed"][1, 0] == 173
    assert not data["blank"]["diff"].any()
    # Changing one unperturbed receiver record must fail the support check.
    fake = data["blank"].copy()
    fake["front"] = fake["front"].copy()
    fake["front"][0, 1882] = 190
    with pytest.raises(ValueError, match="blank"):
        read.front(fake, None, None, 174)


def test_detector():
    result = detect.read()
    compare(result, json.loads((HERE / "scores.json").read_bytes()))
    back = json.loads((HERE / "arrival.json").read_bytes())["scores"]
    for group, last in [(result["b15"], 153), (result["b109"], 375), (back, 430)]:
        assert min(v["last"] for v in group.values() if v["resolved"]) == last
        assert not group["before_contacts"]["resolved"]
        assert group["final"]["resolved"]
    assert norm.cdf(result["b109"]["24"]["distance"] / np.sqrt(12)) < 0.50036
    assert norm.cdf(back["198"]["distance"] / np.sqrt(12)) < 0.500001
    assert all(max(map(abs, row["other_receiver"])) < 5 for row in back.values())
    assert not detect.score([np.zeros(3), np.zeros(3)], [])["resolved"]


def test_score_independent():
    data, _ = packet.load()

    def rows(d, p):
        return np.column_stack(
            [(d[p + "hi"] + d[p + "lo"]) / 2, d[p + "rate"].reshape(-1, 12)]
        )

    for k, t in (("b15", 16), ("b109", 110), ("reply", 174)):
        returning = k == "reply"
        p = "b" if returning else "a"
        if returning:
            data.update(return_packet.load()[0])
        a, b = [rows(data[key], p)[t:443] for key in ("base", k)]
        file = "arrival" if returning else "scores"
        expected = json.loads((HERE / (file + ".json")).read_bytes())[
            "scores" if returning else k
        ]["final"]
        for i in range(2):
            test = (read.TEST if returning else detect.TEST) / (k + f"-{i}.npz")
            with np.load(test) as f:
                y = rows(f, p if returning else "")[: len(a)]
            q = (np.square(y - a).sum() - np.square(y - b).sum()) / (
                2 * np.sqrt(6 * np.square(a - b).sum())
            )
            assert q == pytest.approx(expected["scores"][i])


def test_paired_control():
    from . import power

    report = power.report()
    compare(report, json.loads((HERE / "power.json").read_bytes()))
    assert report["b15"]["paired"] > 6
    assert report["b109"]["paired"] < 3
    assert report["reply"]["paired"] > 6
