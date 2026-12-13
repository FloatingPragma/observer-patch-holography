"""Two angular comparisons from the same twelve registered settings."""

import argparse
from collections import deque
from functools import cache
from hashlib import sha256
from itertools import combinations, product
import json
from math import atan2, pi, sqrt
from pathlib import Path

import numpy as np
from model.executable_model.carrier import CELL_SEAMS
from .. import read as parent

ball = parent.ball
cell = parent.channel.js
HERE = Path(__file__).resolve().parent
PORTS = range(12)
EDGES = {tuple(sorted(edge)) for edge in CELL_SEAMS}
FACES = [face for face in combinations(PORTS, 3) if set(combinations(face, 2)) <= EDGES]


def complex_matrix(m):
    phase = np.exp(2j * pi / 60)
    return np.array(
        [
            [
                sum(float(c) * phase**k for k, c in enumerate(reversed(x.to_list())))
                for x in row
            ]
            for row in m.to_list()
        ]
    )


@cache
def chart():
    generators, opposite = cell.turns()
    data = [[complex_matrix(p) for p in pair] for pair in generators]
    colour, weak = [np.stack(group) for group in zip(*data, strict=True)]
    actions = []
    for p in PORTS:
        turn = cell.pulse(generators[opposite[p]], -12) * cell.pulse(generators[p], 12)
        actions.append(complex_matrix(turn))
    words = [None] * 12
    words[0] = []
    queue = deque([0])
    while queue:
        i = queue.popleft()
        for p, u in enumerate(actions):
            col = u[:3, :3]
            candidate = col @ colour[i] @ col.conj().T
            (match,) = [
                j for j in PORTS if np.linalg.norm(candidate - colour[j]) < 1e-11
            ]
            if words[match] is None:
                words[match] = words[i] + [p]
                queue.append(match)
    assert all(word is not None for word in words)
    return colour, weak, actions, words


def isolate(angle):
    # Four commuting signed copies isolate the exchange 01 <-> 10.
    swap = np.zeros((9, 9), complex)
    for i, j in product(range(3), repeat=2):
        step = ball.swap_term(i + 1, j + 1, -1)
        assert step.flux == -1 and step.collar is None
        swap[3 * (step.left - 1) + step.right - 1, 3 * i + j] = step.amplitude
    u = np.eye(9, dtype=complex)
    for a, b in product((1, -1), repeat=2):
        s = np.kron(np.diag([1, a, b]), np.eye(3))
        h = (a * angle / 2) % (2 * pi)
        value = np.exp(-1j * h)
        gate = ((1 + value) * np.eye(9) + (1 - value) * swap) / 2
        u = s @ gate @ s @ u
    return u


@cache
def splitter():
    perm = np.kron(np.eye(3)[[2, 1, 0]], np.eye(3)[[1, 0, 2]])
    # First interchange 20 and 11, then share 10 equally with 01.
    fix = np.kron(np.eye(3), np.diag([1, -1j, 1]))
    u = fix @ isolate(pi / 4) @ perm.T @ isolate(pi / 2) @ perm
    basis = np.array([[1, 1j, 0], [0, 0, -sqrt(2)], [-1, 1j, 0]]) / sqrt(2)
    init = np.kron(basis, np.eye(3)[:, 0:1])
    result = u @ init
    mask = [0, 1, 3, 4]
    assert np.linalg.norm(np.delete(result, mask, axis=0)) < 1e-11
    return result[mask]


def steer(psi):
    # The first two stocks are a and b. The split pair is j and its spare.
    opening = np.diag([1, 1j]) @ parent.START
    source = np.kron(opening.ravel(), psi)
    readout = ball.exchange(pi / 2) @ np.kron(np.diag([1, 1j]), np.eye(2))
    joint = (np.kron(np.eye(2), np.kron(readout, np.eye(2))) @ source).reshape(2, 4, 2)
    outputs = [ball.marginal(joint[:, i, :]) for i in range(4)]
    np.testing.assert_allclose(sum(outputs), np.eye(2) / 2, atol=1e-12, rtol=0)
    return outputs


def signs(outputs):
    u = np.array([np.trace(a).real for a in outputs])
    v = np.array([parent.signs(a) for a in outputs])
    assert abs(u.sum() - 1) < 1e-12
    return u, v


def trial(i):
    colour, _, actions, words = chart()
    source = np.linalg.eigh(colour[0])[1][:, -1]
    for turn in words[i]:
        source = actions[turn][:3, :3] @ source
    np.testing.assert_allclose(np.outer(source, source.conj()), colour[i], atol=1e-12)
    split = splitter() @ source
    u, v = signs(steer(split))
    # Average both orientations of a random Z sign on j, without the key.
    flipped = np.kron(ball.Z, np.eye(2)) @ split
    ru, rv = signs(steer(flipped))
    spare = split.reshape(2, 2).T
    other = ball.signs(ball.marginal(spare))
    mark = v[1] / u[1]
    np.testing.assert_allclose(other, mark, atol=1e-12, rtol=0)
    erased = (v[1] + rv[1]) / (u[1] + ru[1])
    return mark, dict(
        port=i,
        turns=words[i],
        weights=ball.vector(u),
        signs_per_attempt=list(map(ball.vector, v)),
        spare=ball.vector(other),
        scrambled=ball.vector(erased),
    )


def weak_echo(i, j):
    # Two signed turns during one held visit. The final flux distinguishes
    # a transition, not the intermediate charge within the same visit.
    _, weak, _, _ = chart()
    first = np.eye(2) + (-1j - 1) * weak[i]
    second = np.eye(2) + (1j - 1) * weak[j]
    u = second @ first
    # Orthogonal outcomes of the weak Choi comparison. First two have
    # zero net shift, the other two are separated by the flux record.
    rates = np.array(
        [
            abs(np.trace(u)) ** 2 / 4,
            abs(u[0, 0] - u[1, 1]) ** 2 / 4,
            abs(u[0, 1]) ** 2 / 2,
            abs(u[1, 0]) ** 2 / 2,
        ]
    )
    assert abs(sum(rates) - 1) < 1e-12
    return rates


def embed(gram):
    # Fix axes solely by the first labelled face. Keep both possible
    # handednesses equivalent for the absolute covering count.
    keys = list(FACES[0])
    triangle = np.linalg.cholesky(gram[np.ix_(keys, keys)])
    rays = np.linalg.solve(triangle, gram[keys, :]).T
    np.testing.assert_allclose(rays @ rays.T, gram, atol=1e-12, rtol=0)
    return rays


def tile(gram):
    rays = embed(gram)
    areas = []
    directions = [[2, 3, 7], [-7, 3, 2], [4, -13, 8], [-5, -2, -1]]
    counts = [0] * len(directions)
    for face in FACES:
        a, b, c = rays[list(face)]
        det = abs(np.linalg.det([a, b, c]))
        areas.append(2 * atan2(det, 1 + a @ b + b @ c + c @ a))
        for index, d in enumerate(directions):
            bary = np.linalg.solve(np.stack([a, b, c], axis=1), d)
            assert min(abs(bary)) > 1e-8
            if min(bary) > 0:
                counts[index] += 1
    edges = [gram[i, j] for i, j in sorted(EDGES)]
    return dict(
        edge_dots=ball.vector([min(edges), max(edges)]),
        unsigned_pi=ball.vector(np.array(areas) / pi),
        area_in_skies=ball.rounded(sum(areas) / (4 * pi)),
        probes=directions,
        inside=counts,
    )


def middle(rays):
    """Mix the two forward preparations on each edge, preserving denominators."""
    face = FACES[0]
    mid = []
    for i, j in combinations(face, 2):
        responses = [
            steer(splitter() @ np.linalg.eigh(chart()[0][k])[1][:, -1])[1]
            for k in (i, j)
        ]
        a = sum(responses) / 2
        np.testing.assert_allclose(parent.signs(a), (rays[i] + rays[j]) / 8, atol=1e-13)
        mid.append(a)

    def odd(a, b):
        return float((parent.ODD @ np.kron(a, b) @ parent.ODD).real)

    self_pair = odd(mid[0], mid[0])
    crossed = odd(mid[0], mid[1])
    assert abs(self_pair - odd(mid[1], mid[1])) < 1e-13
    q = (1 - 64 * crossed) / (1 - 64 * self_pair)
    theta = np.arccos(q / (1 + q))
    return dict(
        face=list(face),
        odd_same=ball.rounded(self_pair),
        odd_crossed=ball.rounded(crossed),
        normalized_dot=ball.rounded(q),
        central_share=ball.rounded((3 * theta - pi) / (pi / 5)),
    )


def record(root=None):
    src = ball.path(root)
    basis = parent.HERE / "record.json"
    old = json.loads(basis.read_bytes())
    assert all(old[k] == v for k, v in src.items())
    j = src["sites"][3]
    assert [j, src["reserve"][0], -1] in src["fields"]
    marks, rows = zip(*[trial(i) for i in PORTS], strict=True)
    colour = np.array(marks)
    gram = np.eye(12)
    echoes = []
    for i, j in combinations(PORTS, 2):
        p = weak_echo(i, j)
        gram[i, j] = gram[j, i] = 2 * sqrt(p[0]) - 1
        echoes.append([i, j, *ball.vector(p)])
    return dict(
        **src,
        parent_sha256=sha256(basis.read_bytes()).hexdigest(),
        faces=[list(t) for t in FACES],
        colour=list(rows),
        weak_pair_zero_plus_minus_up_down=echoes,
        split_comparison=tile(colour @ colour.T),
        weak_comparison=tile(gram),
        side_mixtures=middle(colour),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    print(json.dumps(record(parser.parse_args().mounted), indent=2, allow_nan=False))
