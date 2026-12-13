"""Coherent products on all 457 holders, with electric feedback removed as a control."""

from itertools import permutations, product
import json
from pathlib import Path


from ...runner import check
from . import collision as c
from .test_gap import step, price, swap, work


def signed(packet):
    for p in permutations((1, 2, 3)):
        inversions = sum(a > b for i, a in enumerate(p) for b in p[i + 1 :])
        yield tuple(p[i - 1] if i <= 3 else i for i in packet), (-1) ** inversions


def test_full_launches():
    record = c.read()
    check(record, json.loads(Path(c.__file__).with_suffix(".json").read_bytes()))
    path = json.loads(Path(c.binding.__file__).with_suffix(".json").read_bytes())
    layer = path["layers"][0]
    j = c.START + 4
    for name, w in c.ARMS.items():
        observed = record["arms"][name]
        copy = {}
        for (a, x), (b, y) in product(signed(w[:5]), signed(w[5:])):
            word = (0,) * c.START + a + b + (0,) * (len(path["sites"]) - c.START - 10)
            assert price(word) == 28
            copy[word] = x * y / 6
        assert len(copy) == 36
        for feedback in (0, 1):
            after = step(copy, layer, feedback)
            p = sum(
                abs(z) ** 2 for v, z in after.items() if sum(c.Q[t] for t in v[: j + 1])
            )
            odd = sum(
                abs(z - after.get(swap(v, j), 0)) ** 2 / 4 for v, z in after.items()
            )
            assert abs(sum(abs(z) ** 2 for z in after.values()) - 1) < 1e-13
            if feedback:
                assert abs(work(after, layer) - work(copy, layer)) < 1e-11
                assert abs(p - observed["charged_probability"]) < 1e-13
                assert abs(odd - observed["odd_terminal"]) < 1e-13
                increase = sum(
                    abs(z) ** 2 * (price(v) - 28) / 18 for v, z in after.items()
                )
                assert abs(increase - observed["field_gain"]) < 1e-13
                assert (
                    abs(increase - observed["turn_on"] - observed["turn_off"]) < 1e-13
                )
            else:
                assert abs(p - (0 if name == "UU" else 0.5)) < 1e-13
                assert abs(odd - observed["odd_initial"]) < 1e-13
    assert abs(record["inferred_coefficient"] - 1 / 108) < 1e-14
    assert 0.1659 < record["field_contrast"] < 0.1661
