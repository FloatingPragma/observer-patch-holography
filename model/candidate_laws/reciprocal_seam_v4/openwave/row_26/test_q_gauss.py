"""Centrality, cut minima, a circulation ambiguity and a larger alphabet."""

import json
from collections import Counter
from fractions import Fraction as F
from itertools import product

from . import q_gauss as q


def test_record_and_held_charges():
    data = q.report()
    assert data == json.loads(q.OUT.read_text())
    p, h, panel, ids = q.qr.apparatus()
    g = p.chart
    cuts = {key: q.rim(g, h, key) for key in data["cuts"]}
    for edges in cuts.values():
        # Every adjacent face is represented. The bracket with each vanishes.
        assert Counter(g.index[d] for d in edges) == Counter(
            g.index[d[::-1]] for d in edges
        )
    for name, idx in zip(q.qr.NAMES, ids, strict=True):
        target = tuple(data["words"][name]["direct"])
        for shift in (False, True):
            e = q.qr.sharp(h, panel, idx, shift)
            state = e, [F(i % 5, 7) for i in range(len(g.area))]
            for _ in range(3):
                assert q.read(cuts, state[0]) == (target, target)
                state = q.qr.fb.step(g, state)


def test_cut_sizes():
    rows = q.report()
    rims = {k: {frozenset(e) for e in v} for k, v in rows["cuts"].items()}
    assert len(rims["AC"]) == 5 and len(rims["BC"]) == 3
    assert len(rims["AC"] | rims["BC"]) == 6
    assert len(rims["B"] | rims["C"]) == 4
    # Contract each disjoint bypass to one edge. Count differently coloured ends.
    paths = ("AB", "BC", "CD", "AK", "BK", "DK", "AD")
    for names, expected in [(("AC",), 5), (("BC",), 3), (("AC", "BC"), 6)]:
        colours = {v: tuple(v in n for n in names) for v in "ABCD"}
        assert (
            min(
                sum(colours[a] != (k if b == "K" else colours[b]) for a, b in paths)
                for k in product((False, True), repeat=len(names))
            )
            == expected
        )


def test_hidden_circulation_on_three_or_fewer_links():
    p, h, panel, ids = q.qr.apparatus()
    g = p.chart
    _, ab, cd = panel.edges
    states = [q.qr.sharp(h, panel, idx, False) for idx in ids]
    ad, ac, bd, _ = states
    # No other link distinguishes words at handoff.
    for d in g.index:
        if d not in (ab, ab[::-1], cd, cd[::-1]):
            assert len({e[d] for e in states}) == 1
    # From AD mimic BD on AB alone, or from AC mimic BD on both links.
    # Every possible third link is missed by at least one turn.
    ab_only, both = ad.copy(), ac.copy()
    for d in g.boundary[g.index[ab[::-1]]]:
        q.qr.fb.add(ab_only, d, -4)
    for d in g.boundary[g.index[ab]]:
        q.qr.fb.add(both, d, 4)
    for field in (ab_only, both):
        assert (field[ab], field[cd]) == (bd[ab], bd[cd])
    assert all(ab_only[d] == bd[d] or both[d] == bd[d] for d in g.index)


def test_hidden_words_are_real_if_handoff_is_later():
    _, h, panel, ids = q.qr.apparatus()
    words = q.report()["words"]
    for t in (2, 4):
        probs = abs(panel.evolve(t)) ** 2
        for i, word in enumerate(panel.words):
            name = "".join(
                key for key in "ABCD" if word[panel.owners.index(h[key])] == 5
            )
            if i in ids:
                assert words[name]["compact"] == words[name]["direct"]
                assert probs[i] > 1e-6
            else:
                assert words[name]["compact"] != words[name]["direct"] == [0, 0]
                if t == 2:
                    assert probs[i] < 1e-24
                else:
                    assert probs[i] > 0.12
