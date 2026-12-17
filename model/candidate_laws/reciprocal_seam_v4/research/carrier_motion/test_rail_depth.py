"""Check the prediction against independent pilot increments and the blocked branch."""

import json
from math import hypot, log, pi, sin, sqrt

import numpy as np
import pytest

from . import rail_depth as r


def test_replay_and_free_pilots():
    doc = r.make()
    assert doc == json.loads((r.HERE / "rail_depth.json").read_text())
    if (r.ROOT / "free-0-11111-1-P.npy").is_file():
        assert r.make(r.ROOT) == doc
    geo = json.loads((r.HERE / "rail_signals.json").read_text())
    for h in "PQ":
        g = doc["comparisons"][h]
        # A separate reverse field experiment on unit displacements.
        s = np.array(geo["panels"][h]["pilot"])
        y = -np.cumsum(s, axis=0)
        t = np.rint(y * r.GRID[:, None] / r.DEN).astype(int)
        if h == "P":
            effect = t[2] - 27 * t[1]
        else:
            effect = t[1] - 18 * t[0]
        assert list(effect[[3, 4, 5]]) == g["CD_DE_EH"]
        assert effect[8] == g["DL"]
        assert all(value == effect[9] for value in g["held_EF"])
        for kind, sets in doc["angular_comparison"].items():
            err = abs(sets[h]["held_EF_center"] - effect[9])
            assert bool(err <= sets[h]["error_upper"]) == (kind == "classes")
            c = 1 / sqrt(5)
            length = sqrt(5 + 4 * c if kind == "classes" else 3 + 6 * c)
            lo, hi = sets[h]["LF_distance"]
            assert lo < length < hi


def test_single_gate_and_changed_guide():
    data = r.make()
    omega = hypot(pi / 4, 1 / 216)
    stay = 1 - (pi / 4 * sin(omega) / omega) ** 2
    eps = sqrt(log(16 / 0.0005) / (2 * 2**28))
    for g in data["comparisons"].values():
        for s in g["samples"].values():
            assert abs(s["J_positive"] / 2**28 - stay) < eps
            assert s["both_and_J_positive"] > 0
    inputs = json.loads((r.HERE / "rail_signals.json").read_text())
    routes = r.flight(inputs)
    for k, control in data["held"].items():
        # Trace the two origins directly and reject an unresolved same-class encounter.
        a = list(r.NAMES)
        for bond in ["AJ", "DL", "BC", "GA", "BK", "CD", "AB", "DE", "EH", "EF"]:
            i, j = map(r.NAMES.index, bond)
            if a[i] in "BD" or a[j] in "BD":
                assert not (a[i] in "BD" and a[j] in "BD")
            if bond in routes[k]:
                a[i], a[j] = a[j], a[i]
        assert a[-2:] == ["D", "B"] and control[7] == k[7]


def test_corrupt_held_bin():
    data = r.make()
    report = data["evidence"]["P"]
    key = next(iter(data["held"]))
    report["reports"][key][2] += 4
    with pytest.raises(ValueError, match="transfer lattice"):
        r.decode(
            report,
            "P",
            data["evidence"]["unit"],
            r.flight(json.loads((r.HERE / "rail_signals.json").read_text())),
        )
