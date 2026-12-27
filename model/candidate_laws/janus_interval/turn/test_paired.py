"""Paired signals, unchanged angular readings and both failures of the first pilot."""

from collections import Counter
from itertools import product
import json

from ...janus import network
from . import orientation, paired, rule


def test_orientations():
    # At fixed axes and earlier requests the three independent orientations
    # are the only free inputs. Check the marginal law for all pairs.
    words = rule.settle(0, 14885017)[0]
    prior = words[0].reply
    for target in (-1, 1):
        possible = Counter()
        for signs in product((-1, 1), repeat=3):
            settings = [(network.pole(q, v), 0) for q, v in enumerate(signs)]
            adjusted = orientation.choose(prior, settings, target)
            word = [p._replace(q=q) for p, (q, _) in zip(prior, adjusted, strict=True)]
            assert orientation.parity(prior, word) == target
            possible[tuple(p.q for p in word)] += 1
        assert list(possible.values()) == [2]*4
        for i in range(3):
            assert len({(w[i], w[i-1]) for w in possible}) == 4


def test_paired():
    data = paired.collect()
    assert data == json.loads(paired.RECORD.read_text(encoding="utf-8"))
    assert data["count"] == 182 and data["excluded"] == {"9": 7, "10": 3}
    assert len(data["settings"]) == 32
    for case, home, wait, bits, local, direct, through, before in data["settings"]:
        assert local == (None if wait is None else 8+wait)
        assert direct == (7 if case == 1 else local)
        if wait is None:
            assert through is None and bits[:11] == "00001111011"
            continue
        rate = 1 if home == 45 else min(case+1, 3)
        if home == 43 and wait == 0:
            assert bits[-3:] == ("000", "110", "000", "001")[case]
        if home == 43 and case == 3:
            assert through == 12+wait and before == (9, 12, 13)[wait]
        else:
            assert through == (4+wait)*rate
            assert before == (direct-5)*rate
