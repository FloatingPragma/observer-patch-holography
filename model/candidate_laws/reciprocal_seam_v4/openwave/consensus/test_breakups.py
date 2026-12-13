"""Verify the floor on charged orders and the signed fragment eigenvectors."""

from itertools import combinations, product
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

from ...runner import check
from ....reciprocal_seam.electric import swap_term
from . import breakups as b


def test_all_charge_orders_and_neutral_cuts():
    s = []
    for u in combinations(range(10), 2):
        for low in combinations(sorted(set(range(10)) - set(u)), 2):
            word = tuple(4 if i in u else 5 if i in low else 1 for i in range(10))
            f = np.cumsum([b.charge[i] for i in word])
            assert f[-1] == 0 and int(f @ f) >= 12
            s.append(f)
    assert len(s) == 1260
    assert (
        min(
            b.squares(
                tuple(4 if q == 0 else 5 if q < 0 else 1 for q in np.diff(np.r_[0, f]))
            )
            for f in s
        )
        == 12
    )
    assert (np.min(np.array(s) ** 2, axis=0) == [0, 0, 1, 0, 0, 0, 1, 0, 0, 0]).all()


def test_both_detectors_and_switch():
    r = b.read()
    check(r, json.loads(Path(b.__file__).with_suffix(".json").read_bytes()))
    info = b.binding.apparatus(False)
    layers = info["layers"]
    for t, row in enumerate(r["separated"]):
        a, c = row["fragments"]
        bank = {}
        for (x, v), (y, w) in product(
            b.daughter(a["orientation"]).items(), b.daughter(c["orientation"]).items()
        ):
            word = [0] * 457
            for f, z in [(a, x), (c, y)]:
                i = f["start"]
                word[i : i + 5] = z[1:6]
            bank[tuple(word)] = v * w
        assert len(bank) == 144
        active = [j for j in range(456) if any(w[j] or w[j + 1] for w in bank)]
        change = 0
        for w, v in bank.items():
            q = np.cumsum([b.charge[p] for p in w])
            assert int(q @ q) == 12
            for j in active:
                x = swap_term(w[j], w[j + 1], int(q[j]))
                other = w[:j] + (x.left, x.right) + w[j + 2 :]
                assert x.flux == sum(b.charge[p] for p in other[: j + 1])
                delta = v * (v - bank.get(other, 0))
                if j in layers[t]:
                    assert delta == 0
                if j in layers[(t + 1) % 7]:
                    change += delta
        assert Q(change, 144) == Q(row["next_switch_in_g"]) > 0
