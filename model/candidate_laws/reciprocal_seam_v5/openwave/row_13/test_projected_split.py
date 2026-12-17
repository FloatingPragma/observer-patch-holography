"""Exhaust all shell groupings, prove the tag inequality and check the split signal."""

import json
from itertools import combinations, product
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import expm_multiply

from . import projected_split as p

HERE = Path(__file__).parent
BANK = json.loads((HERE / "projected_split.json").read_bytes())


def test_every_shell_assignment_and_exact_colour_bound():
    words = p.u.profile.source.guide(False).data[0]
    radius = np.array(BANK["radii"])
    masks = np.array(list(product((0, 1), repeat=5)))[:, radius]
    for held in p.CERT:
        w = words[words[:, 9] == held, :9]
        paired, gap = p.events(w, radius)
        n = (w == 1) @ masks.T
        q = np.array(p.u.profile.v5.Q)[w] @ masks.T
        split = ((n > 0) & (n < 6) & (q % 3 == 0)).any(1)
        np.testing.assert_array_equal(split, ~paired)
        # Different names at one projected site can be separated on the isolated route.
        assert np.all((w[paired, :4] == 1).sum(1) == 3)
        assert np.all((w[paired, 5:] == 1).sum(1) == 3)
        assert np.all(w[paired, 4] != 1) and np.all(w[gap, 4] == 1)

    g = p.guard
    tags = []
    for w in g.WORDS:
        keys = {tuple(sorted((w[k], w[5 - k]))) for k in range(3)}
        tags.append(len(keys) == 3)
    yes = np.array(tags)
    assert np.array_equal(yes, (g.WORDS[:, :3] == g.WORDS[:, ::-1][:, :3]).sum(1) != 1)
    cuts = [[0, i, j] for i, j in combinations(range(1, 6), 2)]
    frame = np.column_stack([g.sign(c) * g.sign(g.complement(c)) for c in cuts])
    # Twice the hit form minus identity is positive on the entire signed span.
    gram = 2 * frame[yes].T @ frame[yes] - frame.T @ frame
    k = np.argmax(gram.diagonal())
    assert gram[k, k] > 0 and np.array_equal(
        gram * gram[k, k], np.outer(gram[k], gram[k])
    )


def test_local_invisibility_and_first_signal():
    d, orth = p.split_input(None).T
    plus = (d + 1j * orth) / np.sqrt(2)
    states = np.stack((plus, plus.conj()))
    table = np.zeros((2, 3, 3, 3, 3, 3, 3), complex)
    table[(slice(None), *p.guard.WORDS.T)] = states
    blocks = table.transpose(0, 3, 4, 5, 1, 2, 6).reshape(2, 27, 27)
    for parts in (blocks, blocks.transpose(0, 2, 1)):
        marginal = parts @ parts.conj().transpose(0, 2, 1)
        np.testing.assert_allclose(marginal[0], marginal[1], atol=1e-14, rtol=0)
        assert np.linalg.matrix_rank(marginal[0], tol=1e-10) > 1
    # Reflecting the inner determinant component only changes + to - up to phase.
    det = np.zeros((3, 3, 3))
    for a, b, c in product(range(3), repeat=3):
        det[a, b, c] = np.sign((b - a) * (c - a) * (c - b)) / sqrt(6)
    flip = np.eye(27) - 2 * np.outer(det.ravel(), det.ravel())
    np.testing.assert_allclose(flip @ blocks[0], -blocks[1], atol=1e-14, rtol=0)
    g = p.u.profile.source.guide(False)
    frame = p.u.embedding(g)
    for arm, held in (("N", 4), ("P", 5)):
        rec = BANK[arm]["phase"]
        keep = g.data[0][:, 9] == held
        ids = np.repeat(keep, 5)
        w = g.data[0][keep, :9]
        (i,) = np.flatnonzero((w == rec["launch"]).all(1))
        assert p.events(w, np.array(BANK["radii"]))[1][i]
        x = np.zeros((1260, 2), complex)
        x[i * 5 : i * 5 + 5] = frame.T @ states.T
        for t, pair in enumerate(rec["seat1"]):
            if t:
                visits = p.u.split_cost.LAYERS[(t - 1) % 4]
                x = expm_multiply(-1j * g.generator(visits)[ids][:, ids], x)
            observed = (abs(x.reshape(-1, 5, 2)[w[:, 1] == 1]) ** 2).sum((0, 1))
            np.testing.assert_allclose(
                observed, np.array(pair) / BANK["unit"], atol=6e-9, rtol=0
            )
            if t < 6:
                assert abs(observed[0] - observed[1]) < 1e-12
        assert observed[1] - observed[0] > 0.078


def test_all_ages_and_phases():
    data = p.report()
    reference = json.loads((HERE / "fragment_floor.json").read_bytes())
    for k in data.keys() - {"N", "P"}:
        assert data[k] == BANK[k]
    for k in ("homes", "manifest", "unit"):
        assert data[k] == reference[k]
    r = p.base.OUTSIDE
    err = p.base.ERROR
    diff = 0.00005
    assert (2 + 2e-5) * 2e-5 + 1e-7 < diff
    for arm, held, lo, threshold, tags, cap in (
        ("N", 4, [0.815, 2.46], 0.0167, 0.0057, 0.157),
        ("P", 5, [1.000, 2.127], 0.0403, 0.0159, 0.081),
    ):
        for key in ("scores", "minimum_line"):
            np.testing.assert_allclose(data[arm][key], BANK[arm][key], atol=100, rtol=0)
        for key in ("launch", "seat1", "price"):
            np.testing.assert_allclose(
                data[arm]["phase"][key], BANK[arm]["phase"][key], atol=3, rtol=0
            )
        cert = np.array(p.CERT[held])
        measured = np.array(data[arm]["scores"]) / data["unit"]
        assert np.all((measured - cert[:, 1]) * [1, 1, -1] > 0.005)
        alpha, mult = cert[:2].T
        b, norm = cert[2]
        ceiling = np.array(reference[arm]["ceiling"]) / data["unit"]
        assert np.all(alpha * (1 - r) - diff / mult - err > lo)
        assert np.all(ceiling < lo)
        paired = mult[0] * (alpha[0] * (1 - r) - err[0] - ceiling[0]) - diff
        assert paired > threshold and (sqrt(paired / 2) - sqrt(r)) ** 2 > tags
        assert norm * (ceiling[0] + err[0] - b * (1 - r)) + r + diff < cap
        rates = np.array(data[arm]["phase"]["price"]) / data["unit"]
        assert np.all(rates[:, 1] - rates[:, 0] - 2 * err > [0.05, 0.14])
