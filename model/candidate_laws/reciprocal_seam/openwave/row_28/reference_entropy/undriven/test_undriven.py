"""Independent sign reproduction, two-link diagonal algebra and failure controls."""

from hashlib import sha256
from itertools import product
import json
from math import fsum, log
from struct import pack

import numpy as np
import pytest
import sympy as sp

from . import measure as m


def test_record_and_independent_hash():
    saved = json.loads((m.HERE / "record.json").read_bytes())
    assert m.record() == saved
    pairs = json.loads(m.PANEL.read_bytes())["cut"]["strict"]
    for u, v, a, b, i, j, f, g in pairs:
        digest = sha256(
            b"reciprocal-seam-electric\0"
            + pack("<4Q", 2026120202, 0, min(u, v), max(u, v))
        ).digest()
        left_zero = (digest[0] & 1) ^ (u > v)
        assert [i, j] == ([0, -3] if left_zero else [-3, 0])
        assert [f, g] == [i + 3 * (a // 2), j + 3 * (b // 2)]
    n = len(pairs)
    # Convolve the independent bits, without using binomial coefficients.
    histogram = np.array([1.0])
    for _ in pairs:
        histogram = np.convolve(histogram, [0.5, 0.5])
    h = -fsum(w * log(w) for w in histogram)
    for name, v in [("total_flux_shannon", h), ("given_total_flux", n * log(2) - h)]:
        lo, hi = saved["nats_billionths"][name]
        assert lo < v * 10**9 < hi


def test_one_sided_algebra_and_reunion():
    # In the order inside, outside, link. The link bit is relabelled by
    # the known orientation. Each observer can measure its own charge.
    embed = sp.zeros(8, 2)
    embed[2, 0] = embed[5, 1] = 1
    for side in (0, 1):
        images = []
        for a, b in product(range(2), repeat=2):
            factors = [sp.eye(2)] * 3
            factors[side] = sp.zeros(2)
            factors[side][a, b] = 1
            image = embed.T * sp.kronecker_product(*factors) * embed
            assert image.is_diagonal()
            images.append(image)
        assert sp.Matrix([list(x) for x in images]).rank() == 2
    # Conditioning on equal total gives two orthogonal inside records.
    pair = sp.Matrix([1, -1]) / sp.sqrt(2)
    intact = pair * pair.T
    mixed = sp.eye(2) / 2
    assert (intact * intact).trace() == 1 and (intact * mixed).trace() == sp.Rational(
        1, 2
    )
    assert intact.diagonal() == mixed.diagonal()
    state = sp.kronecker_product(embed * pair, embed * pair)
    # Permute to inside pair x outside-with-link pair and trace by contraction.
    x = sp.Matrix(
        4, 16, lambda i, j: state[8 * (4 * (i // 2) + j // 4) + 4 * (i % 2) + j % 4]
    )
    reduced = x * x.T
    assert reduced == sp.eye(4) / 4
    assert reduced.extract([1, 2], [1, 2]) == sp.eye(2) / 4
    assert reduced.extract([1], [1]) == sp.eye(1) / 4
    # An original stock remains with its reference at a single home.
    phi = sp.eye(5) / sp.sqrt(5)
    full = phi.reshape(25, 1)
    assert (full * full.T).rank() == 1 and phi * phi.T == sp.eye(5) / 5


def test_reject_corrupt_peer_and_double_count():
    for error in ("peer", "repeat"):
        data = json.loads(m.PANEL.read_bytes())
        p = data["cut"]["strict"]
        if error == "peer":
            p[0][-1] *= -1
        else:
            p[1] = p[0]
        with pytest.raises(AssertionError):
            m.audit(data)
