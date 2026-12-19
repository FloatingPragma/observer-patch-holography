"""A direct check of the two contrasts and the archived error budget."""

from hashlib import sha256
import json
from math import erfc, sqrt

import numpy as np
import pytest

from .. import records
from . import balance, pair


def test_difference_and_offset():
    name = "shuttle/L2-117093/quiet"
    pin = json.loads((records.ROOT / "manifest.json").read_bytes())["cases"][name]
    info, tape, *_ = records.receive(records.ROOT, name, pin)
    mesh = balance.reader.layout(info)
    A, D = balance.matrices(mesh)
    y = (tape["lo"][1:7] + tape["hi"][1:7]) / 2
    u = np.rint(1024 * tape["rate"][1:6, :, 1]).astype(np.int64)
    w = pair.difference(A, D, u)
    assert not (D @ w.T).any() and not w.sum(axis=0).any()
    target = np.sum(u * (A.T @ np.diff(y, axis=0).T).T)
    reported = pair.measure(w, y)
    assert reported["contrast"] == pytest.approx(target)
    assert abs(target) > 1
    b = np.arange(len(mesh.pair))
    phi = np.arange(mesh.n) ** 2 % 23
    altered = y + b + np.arange(6)[:, None] * (D.T @ phi)
    assert pair.measure(w, altered)["contrast"] == pytest.approx(target)
    assert pair.measure(w, -y)["z"] == pytest.approx(-reported["z"])
    assert pair.measure(0 * w, y)["squares"] == 0
    with pytest.raises(ValueError, match="uncentred"):
        pair.measure(w + 1, y)
    with pytest.raises(ValueError, match="overflow"):
        pair.measure(w * 2**24, y)


def test_paired_receipts():
    r = json.loads((pair.HERE / "pair.json").read_bytes())
    assert r["plan"] == sha256((pair.HERE / "PAIR_PLAN.md").read_bytes()).hexdigest()
    old = pair.surveys.HERE
    assert r["trail"] == sha256((old / "trail.json").read_bytes()).hexdigest()
    trips = json.loads((old / "carriers.json").read_bytes())["histories"]
    assert erfc(r["critical"] / sqrt(2)) * 32 == pytest.approx(0.01)
    assert erfc(r["wider"] / sqrt(2)) * 60 == pytest.approx(0.01)
    verdicts = []
    for seed, group in r["histories"].items():
        for row, trip in zip(group, trips[seed]["passages"], strict=True):
            assert row["trip"] == trip[:5]
            assert row["manifest"] == trips[seed]["manifest"]
            assert 0 < row["near"]["rings"] <= row["quiet"]["rings"]
            p = row["path"]
            assert abs(p["contrast"] - p["prediction"]) <= r["critical"] * p["se"]
            for key in ("path", "quiet", "near"):
                c = row[key]
                assert len(bytes.fromhex(c["digest"])) == 32
                assert c["se"] == pytest.approx(sqrt(3 * c["squares"]))
                assert c["z"] == pytest.approx(c["contrast"] / c["se"])
                for threshold, floor in (
                    ("critical", "floor"),
                    ("wider", "wider_floor"),
                ):
                    lower = max(0, c["contrast"] - r[threshold] * c["se"])
                    assert c[floor] == pytest.approx(lower**2 / c["squares"])
            verdicts.append(row)
    assert len(verdicts) == 8
    for key, ids, wide in (
        ("path", "AEG", "AEG"),
        ("quiet", "ABCDEFGH", "ABCDEFGH"),
        ("near", "ABDEFGH", "BDEFGH"),
    ):
        for floor, expected in (("floor", ids), ("wider_floor", wide)):
            assert (
                "".join(
                    chr(i + 65) for i, v in enumerate(verdicts) if v[key][floor] > 0
                )
                == expected
            )
