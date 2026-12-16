"""Forward replay at the actual F and R contrast and the two null controls."""

from fractions import Fraction
from itertools import product
from math import fsum
import json

import numpy as np

from . import bin_profile as bp

n = bp.n


def replay(rho):
    terms = [[[] for _ in range(4)] for _ in range(4)]
    for i, bits in enumerate(product((0, 1), repeat=5)):
        c = next(j for j, g in enumerate(bp.ex.BINS) if i in g)
        x = rho
        for j, (link, odd) in enumerate(zip((1, 3, 0, 2, 4), bits, strict=True)):
            if j == 2:
                x = n.B @ x @ n.B.conj().T
            proj = (n.ID + (-1) ** odd * n.swap(link)) / 2
            x = proj @ x @ proj
        for word, p in zip(n.WORDS, x.diagonal().real, strict=True):
            e = bp.blind.decode(
                *bits[:3], bits[4], word[0] // 4, word[4] // 4, word[5] // 4
            )
            terms[c][e].append(p)
    # Sum each cell accurately before scaling the small contrast by 2048.
    joint = np.array([[fsum(cell) for cell in row] for row in terms])
    assert abs(joint.sum() - 1) < 1e-12
    return joint


def test_profile():
    blank = n.ID / 20
    directions = bp.h.c.launch_directions()
    directions["V0"], directions["U"] = bp.blind.regional_null.directions()
    for key, want in zip(
        ("F", "R", "V0", "U"), ((1, 0), (0, 0.5), (0, 0), (0, 0)), strict=True
    ):
        d = directions[key] / 4096
        delta = 2048 * (replay(blank + d) - replay(blank - d))
        s = delta.sum(1) @ [0, 1, 2, 2]
        t = delta.sum(0) @ [1, -1, 0, 0]
        np.testing.assert_allclose(bp.infer(s, t), want, rtol=0, atol=1e-12)
        assert abs(s - 9 * np.vdot(n.Q, directions[key]).real / 32) < 1e-12


def test_archive():
    data = bp.report()
    assert data == json.loads(bp.OUT.read_text())
    rows = data["per_unit"]
    assert rows["V0"]["marginal_E_bits"] == "-105/4"
    assert rows["F"]["T"] == "161/16" and rows["R"]["T"] == "-87/32"
    for k in ("F", "R"):
        assert Fraction(rows[k]["crossing"]["max_error"]) < Fraction(8, 10**6)
