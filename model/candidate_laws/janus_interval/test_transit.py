"""Independently check the two assignments and the local class obstruction."""

from collections import Counter
import json

from ..janus_carry.trial import neighbours
from . import transit


def test_transit():
    result = transit.collect()
    assert result == json.loads(transit.RECORD.read_text(encoding="utf-8"))
    path = result["path"]
    assert path == [0, 4, 7, 5, 25, 44, 47, 45, 69]
    plain = result["outcomes"]["plain"]
    for name, experiments in result["outcomes"].items():
        assert experiments[0]["receiver"] == "0"*12
        assert experiments[1]["receiver"].index("1") == 8
        for arm, base in zip(experiments, plain, strict=True):
            changed = [
                h for h, a, b in zip(path[1:], arm["path"], base["path"], strict=True)
                if a != b
            ]
            assert changed == ([] if name == "plain" else [7, 44])


def test_sensitivity_on_every_input():
    # Bit j of table is the output for input triple j.
    live = [
        table for table in range(256)
        if all((table >> x ^ table >> (x ^ k)) & 1 for x in range(8) for k in (1, 2, 4))
    ]
    parity = sum((x.bit_count() & 1) << x for x in range(8))
    assert set(live) == {parity, 255 ^ parity}


def test_memoryless():
    for level in (0, 1):
        near = neighbours(level)

        def disagreements(marks):
            counts = Counter()
            for h, adj in enumerate(near):
                counts[sum((h in marks) != (j in marks) for j in adj)] += 1
            del counts[0]
            return counts

        one = disagreements({0})
        pair = disagreements(set(near[0][:2]))
        assert one == {3: 1, 1: 3}
        assert pair == {3: 2, 2: 1, 1: 4}
        assert [
            f for f in range(0, 16, 2)
            if all(sum(n*(f >> k & 1) for k, n in rows.items()) % 2 == 0
                   for rows in (one, pair))
        ] == [0, 10]
