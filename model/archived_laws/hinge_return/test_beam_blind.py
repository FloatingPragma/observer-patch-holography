"""Exercise the blind inputs and check what survives coarsening the reader."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np
import pytest

from .beam import Bench
from .beam_bit import Reader
from .beam_blind import catalogue, collect
from .beam_reader import MIRROR, panel


@pytest.mark.parametrize("control", [False, True])
def test_hidden_edge(control):
    folder = Path(__file__).parent
    if control:
        folder = folder.parent / "hinge" / "packet_clock"
    observed = collect(control)
    assert observed == json.loads((folder / "beam_blind.json").read_text())
    for arm in observed["scores"]:
        assert arm == dict(unique=0 if control else 33, forecast=33, missing=0)


def test_one_bit_and_fixed_reference():
    configs, z, scale = catalogue(Bench(), False)
    receipt = json.loads(Path(__file__).with_name("beam_bit.json").read_text())
    blind = json.loads(Path(__file__).with_name("beam_blind.json").read_text())
    assert len(receipt["batches"]) == 33 and receipt["analysis"] == blind["analysis"]
    assert receipt["scores"] == [dict(source=660, ambiguous=14, shared=660)] * 2
    chi = panel(MIRROR)
    groups = defaultdict(list)
    for (_, m), y in zip(configs, z, strict=True):
        groups[tuple(y[0].sum(axis=-1))].append(m)
    assert Counter(map(len, groups.values())) == {2: 290, 4: 20}
    for masks in groups.values():
        assert len(set(masks)) == 2
        assert {tuple(sorted(5 - i for i in m)) for m in masks} == set(masks)
        assert not sum(chi.get(m, 0) for m in masks)
    for arm, tag in enumerate(("forward", "reverse")):
        r = Reader(configs, z, arm)
        assert len(r.by_reply) == 653 and len(r.yes) == 7
        assert receipt["analysis"][tag][-1] == [2, "1/36"]
        triples = np.array(list(r.by_reply))
        diff = min(
            np.abs(triples[i + 1 :] - x).max(axis=1).min()
            for i, x in enumerate(triples[:-1])
        )
        assert Q(int(diff), scale) == Q(1, 729)
        labels = np.array([m for e, m in configs])
        # Every single word leaves at least two settings tied somewhere.
        for coordinate in z[:, arm].reshape(len(z), -1).T:
            assert len(set(zip(coordinate, map(tuple, labels)))) > len(set(coordinate))
        pairs = defaultdict(set)
        for (_, m), y in zip(configs, z, strict=True):
            pairs[(y[arm, 2, 0], y[arm, 4, 0])].add(m)
        assert all(len(v) == 1 for v in pairs.values())
        gap = None
        for (_, m), y in zip(configs, z, strict=True):
            own = y[arm, 4]
            options = r.by_reply[tuple(own)]
            assert {k for k, _ in options} == {m}
            if len(options) > 1:
                a, b = (w for _, w in options)
                assert np.array_equal(a[arm], b[arm])
                assert not np.array_equal(a[1 - arm, 5], b[1 - arm, 5])
            (answer,) = r.predict(own, r.bit(y[1 - arm, 4]))
            assert np.array_equal(answer[1], y)
            others = z[(labels != m).any(axis=1), arm, 4]
            delta = int(abs(others - own).max(axis=1).min())
            gap = delta if gap is None else min(gap, delta)
        assert Q(gap, scale) == Q(16, 6561)
        assert r.predict((0, 0, 0), False) == []
