"""Check the local rule and all first returns with an independent tag permutation."""

import json
from itertools import product
from pathlib import Path

import numpy as np
import pytest

from ....unison_reply import front
from ....unison_thread.law import trigger
from . import follow


def test_contact():
    balanced = 0
    for old, peer, new, other in product(range(3), repeat=4):
        if old + peer != new + other or abs(new - other) > 1:
            continue
        balanced += 1
        carried = new if new == old else other
        assert carried == (1 if {old, peer} == {0, 2} else old)
        assert (new != old) == (other != peer)
    assert balanced == 13


def test_inventory():
    result = follow.report()
    assert result == json.loads(Path(__file__).with_name("follow.json").read_bytes())
    rows = result["returns"]
    assert len(rows) == 136
    for panel in (
        follow.runs.first,
        follow.runs.second,
        follow.ordinary_runs,
        follow.circle_runs,
    ):
        for key, (i, t, h) in panel.load():
            candidates = [r for r in rows if r["key"] == key]
            # Swap an array of labels simultaneously with each load transfer.
            # The predicted detector mask uses the law, never an observed sign.
            labels = list(range(20))
            first = {}
            closing = []
            words = front._words(i)
            for n, (lab, w) in enumerate(zip(t["lab"], words, strict=True), 1):
                for a, b in front._contacts(lab):
                    code = w[a, list(lab[a]).index(b)]
                    if code // 27 != code // 3 % 3:
                        labels[a], labels[b] = labels[b], labels[a]
                closing.append(np.argsort(labels).tolist())
                for home in np.flatnonzero(trigger(w)):
                    first.setdefault(labels[home], n)
            expected = {}
            if len(h) >= 2:
                for home in range(20):
                    if (
                        closing[0][home] != home
                        and closing[1][home] == home
                        and first.get(home, 2) >= 2
                    ):
                        expected[home] = [q[home] for q in closing[: first.get(home)]]
            assert expected == {r["start"]: r["closes"] for r in candidates}
            if key == "202612393":
                altered = h.copy()
                altered[1, 0] = 1
                with pytest.raises(ValueError, match="wrong detector"):
                    list(follow.returns(i, t["lab"], altered))


def test_terminal_encounter():
    rows = json.loads(Path(__file__).with_name("follow.json").read_bytes())["returns"]
    by_id = {(r["key"], r["start"]): r for r in rows}
    original = [
        r for r in rows if int(r["key"]) < 202612412 and r["read"] == "on_return"
    ]
    assert sorted(r["load"] for r in original) == [0] * 9 + [2] * 11
    assert all(r["neutralization"][0] == 2 for r in original)
    assert by_id["202612278", 0]["neutralization"] == [2, 15, 6]
    assert by_id["202612223", 0]["crossings"] == by_id["202612511", 0]["crossings"]
    assert by_id["202612511", 0]["neutralization"] is None
    assert by_id["202612393", 0]["closes"] == [1, 0, 4]
    assert by_id["202612519", 6]["closes"] == [15, 6, 15, 6]
    assert by_id["202612519", 6]["last_sign"] == 1
    assert by_id["202612519", 6]["neutralization"] == [4, 15, 6]
