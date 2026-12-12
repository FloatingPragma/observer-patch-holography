"""Recover the selection from the signed histories, without access to the charts."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).parent
DATA = json.loads((HERE / "listen.json").read_bytes())


def test_blind_trigger():
    assert DATA["source_sha256"] == sha256((HERE / "all.json").read_bytes()).hexdigest()
    assert DATA["scale"] == 10**9 and DATA["wait"] == 64 and DATA["threshold"] == 10**4
    smallest = 10**9
    for panel in DATA["panels"]:
        assert len(panel["rows"]) == 7
        assert len(panel["signals"]) == 2 and panel["signals"][0] != panel["signals"][1]
        for row in panel["rows"]:
            assert len(row["answers"]) == 2
            for j, answer in enumerate(row["answers"]):
                assert len(answer["ticks"]) == 64
                amplitudes = [
                    max(abs(v) for t in answer["ticks"] for v in t[k]) for k in (0, 1)
                ]
                assert amplitudes == answer["maxima"]
                if j or sum(row["mask"]) < 2:
                    smallest = min(smallest, *amplitudes)
                    assert min(amplitudes) > DATA["threshold"]
                else:
                    assert amplitudes == [0, 0]
            assert row["heard"] == [sum(row["mask"]) < 2] * 2
    assert smallest == 69122549
    for home in (22, 59):
        a, b = [p for p in DATA["panels"] if p["home"] == home]
        assert a["signals"] == b["signals"]


def test_one_work():
    q = Q(31, 256)
    for panel in DATA["panels"]:
        assert len(panel["predictions"]) == 6
        nominal = panel["predictions"][1]
        assert Q(nominal["y_absent"]) == Q(31, 2040)
        assert Q(nominal["mean_loss"]) == Q(31, 136)
        for row in panel["predictions"]:
            r, t = map(Q, row["vacancy"])
            assert Q(row["retained"]) == (1 - q) ** 2 * (1 + q + r * q)
            assert Q(row["no_common_signal"]) == q * q * (1 - q) * (1 + r + t)
            assert (
                sum(Q(row[k]) for k in ["no_birth", "no_common_signal", "retained"])
                == 1
            )
            delta = Q(row["mean_loss"]) - Q(nominal["mean_loss"])
            assert delta == Q(225, 287) * Q(16, 245) * (
                Q(row["work"]) - Q(nominal["work"])
            )
            assert all(
                abs(a - b) < 3e-9
                for a, b in zip(row["predicted"], row["observed"], strict=True)
            )
