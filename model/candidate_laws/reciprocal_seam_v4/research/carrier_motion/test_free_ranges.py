"""Cross-check the blind trials and the impossibility of a Euclidean three-frame."""

from itertools import permutations
from math import prod

import numpy as np

from . import free_ranges
from .test_motion import same, saved


def determinant(a):
    return sum(
        (-1) ** sum(v > w for i, v in enumerate(p) for w in p[i + 1 :])
        * prod(int(a[i, j]) for i, j in enumerate(p))
        for p in permutations(range(len(a)))
    )


def test_distances_outside_the_common_axial_layer():
    r = free_ranges.run()
    same(r, saved("freecheck"))
    d = np.array(r["squared_ranges"])
    g = (d[0, 1:] + d[1:, :1] - d[1:, 1:]) // 2
    assert np.array_equal(2 * g, d[0, 1:] + d[1:, :1] - d[1:, 1:])
    assert [determinant(g[:i, :i]) for i in range(1, 5)] == [4, 7, 48, 36]
    assert r["lost_square_quarters"] == {"0": 617, "3": 870, "12": 224}
    assert r["held_out"] == 1431


def test_no_analyser_names_or_check_column_needed_to_decode():
    rec, raw = free_ranges.restore()
    arms = rec["sites"]
    for bank, b in enumerate(rec["banks"]):
        for (known, tape), (key, secret) in zip(b["reports"], b["check"], strict=True):
            words = bytes.fromhex(tape)
            data = [
                int.from_bytes(words[i : i + 8], "little")
                for i in range(0, len(words), 8)
            ]
            # Try *all* pairs, including locations on the same side.
            hits = []
            for i, v in enumerate(data):
                for j, w in enumerate(data[:i]):
                    t = (v ^ w) ^ (((1 << 64) - 1) * bank)
                    if t % (1 << 63) == known:
                        hits.append(
                            [(arms[0] + arms[1])[j], (arms[0] + arms[1])[i], t >> 63]
                        )
            assert hits == [[*raw[key], secret]]
