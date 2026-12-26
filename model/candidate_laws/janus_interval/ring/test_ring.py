"""Check the law and the record reader independently, including silent alternatives."""

from fractions import Fraction
from itertools import combinations, product
import json
from math import comb, isqrt, log, sqrt

import numpy as np
import pytest
import sympy as sp

from ...janus_carry.trial import neighbours
from ..turn import angles
from . import law, memory, reader, source, trial


def angular_check(group):
    n = group["readings"]
    mean = (group["axial"]+group["oblique"]/sqrt(5))/n
    assert abs(mean-1/3) <= sqrt(2*log(320)/n)


@pytest.mark.parametrize("level", [0, 1])
def test_locality(level):
    near = [set(row) for row in neighbours(level)]
    for i, j in combinations(range(len(near)), 2):
        # The union of the two stars is a forest.
        assert len(near[i] & near[j]) <= int(j not in near[i])
    # Fix the common axis by symmetry, enumerate the six leaf choices on each end.
    # Check the whole indicator table for any pair overlapping at a single axis.
    for centered in (False, True):
        # If adjacent, share one edge. Else share a leaf. Pin one vertex to zero.
        edges = ([(0, 1), (0, 2), (0, 3), (1, 4), (1, 5)] if centered else
                 [(1, 0), (1, 2), (1, 3), (4, 0), (4, 5), (4, 6)])
        hist = {}
        for choice in product(range(6), repeat=len(edges)):
            colors = (0, *choice)
            key = tuple(colors[x] != colors[y] for x, y in edges)
            hist[key] = hist.get(key, 0)+1
        assert len(hist) == 2**len(edges)
        assert all(count == 5**sum(key) for key, count in hist.items())
    # The first signed response excludes exactly one slot on an oblique reversal.
    for step in range(5):
        assert [code for code in angles.CODES if angles.likelihood(code, step) == 0] == [6+step]


@pytest.mark.parametrize("level", [0, 1])
def test_exact_propagator(level):
    # Independent linear map on directed reports. Use integer powers scaled by 15.
    near = neighbours(level)
    rings, faces, _ = reader.surface(near)
    degree = np.array(list(map(len, faces)))
    directed = [(i, j) for i, row in enumerate(faces) for j in row]
    n = len(directed)
    assert n == len(set(directed)) == 3*len(near)
    source = np.zeros((len(rings), n), dtype=np.int64)
    dest = np.zeros_like(source)
    step = np.zeros((n, n), dtype=np.int64)
    for k, (i, j) in enumerate(directed):
        source[i, k] = dest[j, k] = 1
        for other in faces[j]:
            step[directed.index((j, other)), k] = 30//degree[j]-15*(i == other)
    assert np.array_equal(step.T @ step, 225*np.eye(n, dtype=np.int64))
    assert np.all(step.sum(axis=0) == 15)
    adj = source @ dest.T
    assert np.array_equal(adj, adj.T)
    previous, current = source, 15*dest
    outputs = [previous, current]
    for _ in range(4):
        nxt = current @ step
        assert np.array_equal(nxt, (adj*(30//degree)) @ current-225*previous)
        previous, current = current, nxt
        outputs.append(nxt)
    for t, row in enumerate(outputs):
        assert np.array_equal(row @ row.T, 225**t*np.diag(degree))
        for s in range(t):
            assert np.array_equal(row @ outputs[s].T, 225**s * outputs[t-s] @ source.T)
    # A distant pair beyond the support of the centered momentum covariance.
    j = (11, 37)[level]
    assert all((row @ source.T)[0, j] == 0 for row in outputs[:3])
    p = (outputs[2]-225*outputs[0])
    assert (p @ p.T)[0, j] == 0
    transition = sp.Matrix((30//degree)[:, None]*adj)
    square = transition**2
    assert square[0, j] == 0
    assert (square**(level+2))[0, j] > 0
    pair = ((180, 36), (100, 25))[level]
    for value in pair:
        assert (square-sp.eye(len(faces))*value).det() == 0
    ratio = Fraction(900-pair[1], 900-pair[0])
    for x in (ratio, ratio/5):
        assert any(isqrt(v)**2 != v for v in (x.numerator, x.denominator))


@pytest.mark.parametrize("level", [0, 1])
def test_memory_spectrum(level):
    _, faces, _ = reader.surface(neighbours(level))
    adj = np.array([[j in row for j in range(len(faces))] for row in faces])
    d = adj.sum(axis=1)
    b = np.linalg.eigvalsh(adj / np.sqrt(d[:, None]*d))[0:-1]
    theta = np.arccos(b)
    expected = [
        [(0.959592, 0.757984, 0.045549), (0.353335, 0.071197, 0.285224),
         (0.363839, 0.103977, 0.330546)],
        [(0.991079, 0.730771, 0.281790), (0.815897, 0.140398, 0.546029),
         (0.532763, 0.122110, 0.470124)],
    ][level]
    transfer = np.zeros_like(theta, dtype=complex)
    for m, target in enumerate(expected):
        transfer += comb(2*m, m)*np.exp(2j*m*theta)/4**m
        power = 2*np.sin(theta)*abs(transfer)**2
        actual = (max(abs(power-1)), np.mean((power-1)**2),
                  (power.max()-power.min())/(power.max()+power.min()))
        assert actual == pytest.approx(target, abs=1e-6)


def test_packet_and_memory():
    for k in range(6):
        x = 45**k
        rows = ((-x, x), (0, x-1), (1-x, 1))
        assert law.unpack(law.pack(rows, k)) == rows
    for data in (b"", bytes(7), bytes([24]*6), bytes([1, 12]*6)):
        with pytest.raises(ValueError):
            law.unpack(data)
    bins = [Fraction()]
    for t in range(40):
        bins = law.split(bins, Fraction(t == 0))
        assert sum(bins) == 1
        assert bins[t+1] == (Fraction() if t % 2 else Fraction(comb(t, t//2), 2**t))


def test_return_weights():
    # Square the generating series for the central weights by direct convolution.
    central = [Fraction(comb(2*k, k), 4**k) for k in range(40)]
    for n in range(40):
        assert sum(central[i]*central[n-i] for i in range(n+1)) == 1
    # Any agreement in shape at three distinct cosines forces both endpoint zeros.
    z, a, b = sp.symbols("z a b")
    c = 1-a-b
    d = (1-c*z)**2-4*a*b*z*z
    assert sp.expand(d.subs(z, 1)-(a-b)**2) == 0
    assert sp.expand(d.subs(z, -1)-(a-b)**2-4*c) == 0


@pytest.mark.parametrize("level", [0, 1])
def test_records(level):
    data = trial.collect(level)
    assert data == json.loads(trial.RECORD.read_text(encoding="utf-8"))[level]
    for arm in ("wave", "return"):
        angular_check(data[arm]["launch"])
        if level:
            angular_check(data[arm]["forecast"])
    if level:
        for correct, rival in (("wave", "return"), ("return", "wave")):
            final = data[correct]["forecast"]
            assert final[correct+"_excluded"] == 0 < final[rival+"_excluded"]
            assert final["mean_excluded"] > 0


def test_memory_records():
    data = memory.collect()
    assert data == json.loads(memory.RECORD.read_text(encoding="utf-8"))
    for correct, rival in (("split", "instant"), ("instant", "split")):
        angular_check(data[correct])
        assert data[correct][correct+"_excluded"] == 0 < data[correct][rival+"_excluded"]
        assert data[correct]["retain_excluded"] > 0


def test_source_compensation():
    # Kill the paths on their first return. Their convolution with all returns is exact.
    first = [Fraction()]
    alive = {0: Fraction(1)}
    for t in range(1, 41):
        moved = {}
        for i, weight in alive.items():
            for j in (i-1, i+1):
                moved[j] = moved.get(j, 0)+weight/2
        first.append(moved.pop(0, Fraction()))
        alive = moved
        assert first[t] == (0 if t % 2 else Fraction(comb(t, t//2), (t-1)*2**t))
        assert memory.center([1]+[-x for x in first[1:]]) == 0


def test_all_inputs():
    data = source.collect()
    assert data == json.loads(source.RECORD.read_text(encoding="utf-8"))
    assert data["rank"] == 124 and data["links"] == 120
    for arm, alternative in (("withdraw", "single"), ("single", "withdraw")):
        stats = data[arm]
        assert stats["means"] == 80*4*42
        assert stats[arm+"_excluded"] == 0 < stats[alternative+"_excluded"]
        assert stats["silent_excluded"] > 0 and stats["reversed_excluded"] > 0
