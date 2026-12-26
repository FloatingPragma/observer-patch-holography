"""An independent check of the binary decoder and contraction bound."""

from itertools import product
import json
from math import fsum, log, log1p, sqrt

import numpy as np
import pytest

from .. import law, reader
from . import memory, trial


def test_product_optimum_against_all_two_input_rivals():
    # Keep one word fixed. Against every rival pair compare all 144 outputs.
    g = np.array([[reader.turn.dot(i, j) for j in range(12)] for i in range(12)])
    k = (1+g)/12
    for r in range(1, 5):
        h = np.linalg.matrix_power(k, 2*r-1)
        joint = np.kron(h, h)
        tv = 0.5*np.abs(joint-joint[0]).sum(axis=1)
        z = memory.OPPOSITE[0]
        assert tv.max() == pytest.approx(tv[12*z+z])
        assert (1+tv.max())/2 == pytest.approx(memory.optimum(2, r))
        capacity, upper = memory.limits(2, r)
        assert tv.max() <= upper
        assert capacity == pytest.approx(fsum(p*log(p*144, 2) for p in joint[0] if p))


def test_guesses_against_forward_indices():
    for level in range(2):
        data = law.turn.record(level, law.settle(level, 4422, "routed"))
        near, books = data["near"], data["books"]
        seen = list(memory.evaluate(data))
        count = len(books[0])-2
        scores = [[] for _ in range(count)]
        # Walk each initial sign forward. No inverse permutation, launch
        # normalization, histogram or axis grouping from the decoder.
        for h, row in enumerate(near):
            for k, peer in enumerate(row):
                p = reader.turn.signed(books[h][0][0][k+1])
                author, prev = peer, h
                for i in range(count):
                    slot = near[author].index(prev)
                    word = books[author][i+1][0]
                    j = reader.turn.signed(word[1+2*slot])
                    scores[i].append(reader.turn.dot(p, j))
                    prev, author = author, near[author][(slot-word[0]) % 3]
        for i, row in enumerate(scores):
            if i == 0 and 1 in row:
                assert seen[i] == 1
                continue
            t = 9.0**(-i)
            value = fsum((log1p(t*v)-log1p(-t*v))/t for v in row)
            assert seen[i] == (1 if value > 1e-8 else -1 if value < -1e-8 else 0)


def test_one_bit_counts():
    released = [s for s in json.loads((trial.HERE / "results.json").read_text())
                if s["rule"] == "routed"]
    rows = json.loads((trial.HERE / "memory.json").read_text())
    for original, row in zip(released, rows, strict=True):
        assert original["digest"] == row["digest"]
        n = original["count"]
        m = 60*4**row["level"]
        assert len(row["counts"]) == (5, 11)[row["level"]]
        for r, (yes, tie, no) in enumerate(row["counts"], 1):
            assert yes+tie+no == n
            predicted = memory.optimum(m, r)
            assert abs((yes+tie/2)/n-predicted) < sqrt(log(640)/(2*n))
            assert 2*predicted-1 < memory.limits(m, r)[1]+1e-12


def test_large_count_without_subtraction():
    # For |t| < 1 bound f from above by t^2 / (2(1-t^2)).
    # For the affinity use 1-A^(2m) <= 2m (1-A).
    m = 60*4**202
    for r in (65, 66, 70, 72):
        t = 9.0**(1-r)
        c0 = m*t*t/(6*log(2))
        c, tv = memory.limits(m, r)
        assert c == pytest.approx(c0, rel=1e-13, abs=0)
        assert tv <= sqrt(m/3)*t*(1+1e-14)
    assert memory.limits(m, 65)[0] > 4
    assert memory.limits(m, 66)[0] < 0.053
    assert memory.limits(m, 72)[1] < 5.10e-7
