"""Check the two measurements against the full oriented incidence operator."""

from collections import defaultdict
from itertools import combinations
import json
from math import sqrt

import numpy as np
import pytest

from ...unison_loom import reader
from ..cycles import prices
from . import before, local, odds, read
from .test_relay import check_json


def test_localization():
    late = local.run()
    both = before.run()
    for report, name in [(late, "local"), (both, "before")]:
        check_json(report, json.loads((read.HERE / f"{name}.json").read_bytes()))
    assert late["count"] == 4002
    assert sum(r["joint"] for r in late["histories"].values()) == 11
    assert both["cutoff"] == pytest.approx(4.753424308822899)
    faces = np.load(read.HERE / "faces.npy", allow_pickle=False).tolist()
    contacts = defaultdict(list)
    peers = [[] for _ in faces]
    for i, face in enumerate(faces):
        for edge in combinations(sorted(face), 2):
            contacts[edge].append(i)
    for edge in sorted(contacts):
        a, b = contacts[edge]
        peers[a].append(b)
        peers[b].append(a)
    mesh = reader.layout(dict(faces=faces, partners=peers, level=3))
    B = prices.kick_matrix(mesh).toarray()
    for seed, report in both["histories"].items():
        data = odds.load(seed)
        result = []
        early = after = 0
        for k in np.flatnonzero(data["actual"] * data["gradient"] < 0):
            i, q, m, t = [int(data[name][k]) for name in ("i", "q", "actual", "t")]
            e, f = [int(data[name][k]) for name in ("a", "b")][::m]
            j, alternative = (int(mesh.pair[z].sum()) - i for z in (e, f))
            delta = q * (np.sign(j - i) * B[e] - np.sign(alternative - i) * B[f])
            se = sqrt(6 + 39 / 25 * (delta @ delta))
            x = m * (data["y"][k] + data["kick"][k])
            y = m * data["next"][k]
            first = x - both["cutoff"] * se
            second = y - both["cutoff"] * sqrt(6)
            early += int(first > 0)
            after += int(second > 0)
            if min(first, second) > 0:
                row = report["records"][len(result)]
                assert row["se"] == pytest.approx(se)
                assert row["lower_before"] == pytest.approx(first)
                assert row["lower_after"] == pytest.approx(second)
                result.append((t, i, q, e, j, f, alternative))
        assert (early, after, len(result)) == (
            (10, 11, 8) if seed == "1130007" else (0, 0, 0)
        )
        assert (early, after, len(result)) == (
            report["earlier"],
            report["following"],
            report["both"],
        )
        assert result == [
            tuple(
                row[name]
                for name in (
                    "label",
                    "home",
                    "charge",
                    "edge",
                    "recipient",
                    "other",
                    "alternative",
                )
            )
            for row in report["records"]
        ]


def test_first_contact_at_708():
    d = odds.load("1130007")
    (k,) = np.flatnonzero((d["i"] == 752) & (d["t"] == 3605))
    assert d["actual"][k] == d["q"][k] == 1
    assert d["a"][k] == 146 and d["b"][k] == 147
    assert d["f"][k] == d["J"][k] == 0
    assert d["gradient"][k] < 0 < d["close"][k]
    _, table = read.load("1130007")
    (p,) = np.flatnonzero((table["t"] == 3606) & (table["e"] == 146))
    assert table["src"][p] == 146
    assert table["delta"][p] == table["s"][p] == table["f"][p] == 1
