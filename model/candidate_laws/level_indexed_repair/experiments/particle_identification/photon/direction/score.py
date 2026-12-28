"""Decode the first lap at separate corners and its measured tag at the receivers."""

from collections import Counter
import json
from pathlib import Path


face = [11, 24, 43, 64, 41, 22]
data = json.loads(Path(__file__).with_name("readings.json").read_bytes())
pair_scores = Counter()
for name, pair in data.items():
    setting = name.split("-")[-1]
    for direction, row in pair.items():
        sign = 1 if direction == "positive" else -1
        c = Counter()
        for u, _, _, _, v, _, _ in row["tickets"][:6]:
            assert u in face and v in face
            i = face.index(u)
            assert v == face[(i + sign) % 6]
            c[u] += sign
            c[v] += sign
        assert [sum(c[x] for x in f) for f in [face[::2], face[1::2]]] == row[
            "lapFromEachGroup"
        ]
        outlet = row["tickets"][-5]
        assert (outlet[0], *outlet[2:5]) == (11, 2, 1, 2)
        assert [x[4] for x in row["tickets"][-5:]] == [2, 1, 4, 13, 4]
        if setting in ("together", "blank"):
            assert row["commonPages"] == row["acknowledged"] == []
        else:
            [item] = row["journal4"][-1]["acknowledged"]
            decoded = (
                1
                if item["sources"] == [0, 2]
                else -1
                if item["sources"] == [1, 2]
                else 0
            )
            assert decoded and decoded * (1 if setting == "forward" else -1) == sign
            assert (
                item["AdaAcknowledgementCredit"]
                == row["journal4"][-1]["clock"]["credit"]
                == 2
            )
            assert all(
                saved[2] == row["commonPages"]
                for saved in list(row["carriedPages"].values())[-5:]
            )
            pair_scores[setting] += 1
    assert pair["positive"]["continuation"] == pair["negative"]["continuation"]
    assert (
        pair["positive"]["mechanicsAtOutlet"] == pair["negative"]["mechanicsAtOutlet"]
    )
    if setting in ("blank", "together"):
        for k in ("journal4", "journal13", "commonPages"):
            assert pair["positive"][k] == pair["negative"][k]
for seed in (1499, 1501):
    print(seed, data[f"{seed}-far-forward"]["positive"]["continuation"])
print("Correct first-lap signs from 4's acknowledged copies", dict(pair_scores))
