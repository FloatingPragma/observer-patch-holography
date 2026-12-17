"""Check fresh local clock estimates against the full generator and a blind control."""

import json

import numpy as np

from . import probe as p


def test_all_homes():
    saved = json.loads((p.HERE / "result.json").read_text())
    result = p.evaluate()
    for actual, stored in zip(result["trees"], saved["trees"], strict=True):
        assert actual["counts"] == stored["counts"]
        assert actual["bounds"]["max_held_error"] < 7 * p.EPS
        for tag, t in (
            ("flow", 64),
            ("slower", 128),
            ("hits", actual["branch"]["duration"]),
        ):
            a, b = actual["period_envelopes"][tag]
            assert a < t < b
        assert max(actual["period_envelopes"]["hits"]) < 34
        assert actual["bounds"]["min_one_read_gap"] > 1e-4


def test_equal_weight_pair():
    reg = p.survey.response.load()[0]
    sites = reg["sites"]
    U = p.fixed_order(sites, reg["order"], (0, 6))
    pair = p.invisible_pair(U, sites)
    assert {int(k) for k, (a, b) in pair.items() if b == "0"} == {
        787,
        796,
        1106,
        1107,
        1112,
        1113,
        1114,
        1117,
        1118,
    }
    assert all(a == "2/21" for a, b in pair.values() if b == "0")
    z, V = np.linalg.eig(U)
    for sign in (1, -1):
        target = (sign * np.sqrt(7) - 3j) / 4
        i = np.argmin(abs(z - target))
        assert abs(z[i] - target) < 1e-12
        assert abs(abs(V[sites.index(1113), i]) ** 2 - 1 / 21) < 1e-12


def test_hit_only_reference():
    # Compare the pooled hit reference with the unitary action, computing modes
    # in a separate basis and using no winding integers.
    reg, words, arch = p.survey.response.load()
    report = json.loads((p.HERE / "result.json").read_text())
    for item in report["trees"]:
        omit = tuple(item["omitted"])
        region = p.survey.region(reg, ("clock", omit, 1113, 1, 1113))
        U = p.survey.physical(region, words[arch], 0)
        z, V = np.linalg.eig(U)
        r = (abs(V) ** 2).T @ item["mix"]["hits"][:15]
        assert abs(sum(r) - 1) < 1e-12 and min(r) > 0
        assert (
            np.max(
                abs(
                    np.exp(1j * item["branch"]["duration"] * np.log(r)) * z
                    - (np.exp(1j * item["branch"]["duration"] * np.log(r)) * z)[0]
                )
            )
            < 1e-10
        )
