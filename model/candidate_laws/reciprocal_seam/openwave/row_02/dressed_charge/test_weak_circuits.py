"""Electrical, mechanical and pointer checks on all 64 apertures."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np
import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_circuits as q


def test_replay_and_aperture_controls():
    deposit = json.loads(Path(q.__file__).with_suffix(".json").read_bytes())
    current = q.run()
    assert len(current["rows"]) == 64
    for new, old in zip(current["rows"], deposit["rows"], strict=True):
        # The integers in the drive and exact energy bills must match.
        # Read both the deposited and freshly simulated signs.
        for control in [new.pop("control"), old.pop("control")]:
            assert len(control) == 2
            for pair in control:
                contrast = np.linalg.norm([2*p/q.N-1 for p in pair])
                if new["mask"]:
                    assert contrast < .397
                else:
                    assert contrast > .9999
        for counts in [new.pop("counts"), old.pop("counts")]:
            for n, pair in zip(q.WAITS, counts, strict=True):
                assert np.linalg.norm([2*p/q.N-1 for p in pair]) > .9999
                lo, hi = q.interval(pair, n)
                work = float(F(old["work"]))
                assert lo < work < hi
                if n == 27:
                    assert max(work-lo, hi-work) < 3.8e-6
        if new["mask"]:
            assert 0 < F(new["residual"]) < F(103, 10**20)
            assert F(new["changed"]) > 14
            assert new["waits"] == (72 if new["mask"] in (21, 29) else 36)
        else:
            assert new["residual"] == new["work"] == "0"
            assert new["waits"] == 0 and new["peak"] == "13/36"
        assert F(new["peak"]) < 531
        assert new["swaps"] <= 18442
    assert deposit == current


def test_division_on_every_face():
    for mask in range(64):
        _, c, a = q.chart(mask)
        n = c.cols
        eye = sp.eye(n)
        s = 2*eye-a.inv()*c.T*c/9
        blocks = q.third(s*18)
        assert all(t.is_Integer for b in blocks for t in b)
        actual = blocks[0]+s*blocks[1]
        if len(blocks) == 3:
            actual += (s**2-2*eye)*blocks[2]
        assert actual == eye/3


def gradient(links, labels):
    # Independent grounded solve on observers, with no cycle projection.
    sites = sorted(labels)
    d = sp.Matrix([[int(u == i)-int(v == i) for u, v in links] for i in sites[:-1]])
    charges = sp.Matrix([q.opened.t.Q[labels[i]] for i in sites[:-1]])
    return d.T*(d*d.T).inv()*charges


@pytest.mark.parametrize("mask", [0, 1, 21, 29, 63])
def test_forward_word_and_interference(mask):
    # Shorter division leaves a visible residual. Check its phase and
    # contrast using the ordered Weyl product from Row 31.
    phase = q.opened.t.phase
    links, c, a = q.chart(mask)
    labels = q.stocks(links, q.SITES[0])
    faces = [[(i, int(s)) for i, s in enumerate(column) if s] for column in c.T.tolist()]
    chart = phase.FieldChart(sorted(labels), links, faces, list(map(int, a.diagonal())))
    start = gradient(links, labels)
    assert q.initial(links, c) == start
    w, steps = q.book(mask, links, c)
    coeffs, miss = q.synthesize(c, a, w, digits=2)
    result = q.replay(c, a, start, w, coeffs, steps)
    ops = []
    electric = np.array(start, float).ravel()
    magnetic = np.zeros(c.cols)
    cm, am = np.array(c, float), np.array(a, float)
    peak = electric@electric/36
    for t, i in enumerate(range(1-len(coeffs), len(coeffs))):
        word = []
        if i == 0:
            word.extend(zip(q.SITES[:2], q.SITES[1:3], strict=True))
        seat = q.SITES[0 if i < 0 else 2]
        for k, rim in zip(coeffs[abs(i)], q.rims(mask), strict=True):
            road = q.circuit(rim, seat)
            word.extend((road if k > 0 else road[::-1])*abs(int(k)))
        delta = [0]*len(links)
        for u, v in word:
            edge = links.index(tuple(sorted((u, v))))
            before = q.opened.t.Q[labels[u]]
            labels[u], labels[v] = labels[v], labels[u]
            inc = (1 if u < v else -1)*(q.opened.t.Q[labels[u]]-before)
            delta[edge] += inc
            electric[edge] += inc
            cost = electric@electric+magnetic@am@magnetic-magnetic@cm.T@electric/3
            peak = max(peak, cost/36)
        assert labels == q.stocks(links, seat)
        ops.append((tuple(map(F, delta)), t))
        if i < len(coeffs)-1:
            magnetic -= np.linalg.solve(am, cm.T@electric)/3
            electric += cm@magnetic/3
    assert abs(float(result["peak"])-peak) < 1e-10
    end = gradient(links, labels)
    assert result["work"] == (end.dot(end)-start.dot(start))/36
    assert abs(float(result["residual"]+end.dot(end)/36)-cost/36) < 1e-10
    n = 9
    late = [(kick, t+n) for kick, t in ops]
    angle = phase.phase_kappa(chart, tuple(map(F, start)), late, ops)/18
    contrast = phase.Vacuum(chart).visibility(chart, late, ops, 18)
    expected = contrast*np.exp(1j*float(angle))
    observed = q.mean(c, a, miss, result["work"], n)
    assert abs(expected-observed) < 1e-11
    if mask:
        assert abs(observed) < 1-1e-8
        assert abs(np.angle(observed)+float(result["work"])*n/3) > 1e-8


def test_pointer_controls():
    rng = np.random.default_rng(42)
    links, c, a = q.chart(63)
    w, _ = q.book(63, links, c)
    _, miss = q.synthesize(c, a, w)
    # Detect a planted differential price. A common price cancels.
    for left, right in [(0, 0), (3, 3), (3, 3+F(1, 12))]:
        for n in q.WAITS:
            plus = q.count(rng, q.mean(c, a, miss, right-left, n))
            lo, hi = q.interval(plus, n)
            assert lo < right-left < hi
            assert (lo > 0) == (left != right)
    for pair in [[q.N//2]*2, [q.N+1, 0], [0, q.N//2]]:
        with pytest.raises(ValueError):
            q.interval(pair, 9)
