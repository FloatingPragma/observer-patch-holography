"""Infer a linear response on fresh launches with no matched noise or hidden trajectory."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ...janus import network
from ...janus_carry.trial import encoded, neighbours
from . import law, memory, reader, trial

RECORD = Path(__file__).with_name("source.json")
UNIT = 8*15**4


class Switch:
    def __init__(self, peer, signs, withdraw, start=4):
        self.peer = peer
        self.signs = signs
        self.withdraw = withdraw
        self.start = start

    def __call__(self, t, old, heard):
        if t in (self.start-1, self.start):
            q = (old if self.peer is None else heard[self.peer]).word[0].q
            if t == self.start-1:
                self.prior = q
            else:
                self.sign = network.side(self.prior, q)
                return {slot: 2*self.sign*v for slot, v in self.signs.items()}
        if t == self.start+4 and self.withdraw:
            return {slot: -self.sign*v for slot, v in self.signs.items()}
        return {}


def switches(near, h, k, withdraw=False, start=4):
    """The two other homes use only the selected author's earlier direct words."""
    i, j = near[h][k-1], near[h][k]
    return {
        h: Switch(None, {(k, 0): -1, (k, 1): 1}, withdraw, start),
        i: Switch(h, {(near[i].index(h), 1): -1}, withdraw, start),
        j: Switch(h, {((near[j].index(h)+1) % 3, 0): 1}, withdraw, start),
    }


def run(near, seed, h, k, withdraw, order=None):
    drives = switches(near, h, k, withdraw)
    return law.settle(1, seed, memory=True, order=order, drives=drives)


def work(near, books, h, k, sign, withdraw, stats):
    """Verify both copies of each transfer and account for the external change."""
    before = 3*len(books)
    for s, t in enumerate(range(2, 12, 2)):
        rows = [law.unpack(log[t].reply.pulses) for log in books]
        for a, contacts in enumerate(near):
            for d, b in enumerate(contacts):
                assert rows[a][d][1] == rows[b][(near[b].index(a)+1) % 3][0]
        after = Fraction(sum(x*x for row in rows for _, x in row), 225**s)
        kick = sign*{4: 2, 8: -int(withdraw)}.get(t, 0)
        x, y = rows[h][(k+1) % 3][0], rows[h][k-1][1]
        delta = Fraction(2*kick*(x-y), 15**s)-2*kick**2
        assert after-before == delta
        if kick:
            stats[str(t), (delta > 0)-(delta < 0)] += 1
        before = after


def read(near, atlas, books, h, k):
    rings, _, index = atlas
    degree = [len(f) for f in rings]
    first = reader.initial(near, rings, [reader.launch(log) for log in books])
    sign = network.side(books[h][2].reply.word[0].q, books[h][3].reply.word[0].q)
    plus, minus = [index[h, near[h][i]] for i in ((k+1) % 3, k-1)]
    dipole = [sign*((f == plus)-(f == minus)) for f in range(len(rings))]
    outgoing, incoming = [[int(v*n) for v, n in zip(col, degree, strict=True)] for col in first]
    data = outgoing+incoming[:-1]+dipole[:-1]
    measured = {}
    for i, log in enumerate(books):
        local = [index[i, j] for j in near[i]]
        slots = reader.slots(near, i, [degree[f] for f in local])
        for f, values in zip(local, zip(*(reader.measure(log, t, slots)
                                         for t in (4, 6, 8, 10, 12)), strict=True), strict=True):
            totals = tuple(memory.center(values[:s])*degree[f]*UNIT for s in range(2, 6))
            assert all(v.denominator == 1 for v in totals)
            assert measured.setdefault(f, totals) == totals
    return sign, data, [[int(measured[f][s]) for f in range(len(rings))] for s in range(4)]


def zero_variance(faces, data, stored):
    """Return n times the fourth-comparison constraint, in whole report units."""
    n = len(faces)
    outgoing, incoming, marks = data[:n], data[n:2*n-1], data[2*n-1:]
    first = incoming+[sum(outgoing)-sum(incoming)]
    drive = marks+[-sum(marks)]
    second, third, fourth = stored[:3]
    witness = []
    for i, row in enumerate(faces):
        value = fourth[i]+Fraction(second[i], 2)
        value += sum(Fraction(UNIT*first[j]-2*third[j], len(faces[j])) for j in row)
        witness.append(value/UNIT)
    return witness, drive


def responses(faces):
    """Impulse at each ring. Columns give the total observed at each destination."""
    degree = np.array(list(map(len, faces)))
    adj = np.array([[j in row for j in range(len(faces))] for row in faces])
    prior = np.zeros_like(adj, dtype=np.int64)
    now = np.zeros_like(prior)
    np.fill_diagonal(now, 2*UNIT)
    answer = []
    for _ in range(4):
        assert np.array_equal(now*degree, (now*degree).T)
        answer.append(now)
        product = (adj*(30//degree)) @ now
        assert not (product % 15).any()
        prior, now = now, product//15-prior
    return np.array(answer)


def infer(dipoles):
    """Recover the contact matrix from lag two, assuming zero return in one step."""
    effects = np.pad(dipoles[1], ((0, 0), (0, 1)))
    transfer = effects-np.diag(effects)[:, None]
    graph = transfer > 0
    if not (graph.T == graph).all() or graph.diagonal().any():
        raise ValueError("Nonreciprocal propagation")
    if not (transfer*graph.sum(axis=0) == 4*UNIT*graph).all():
        raise ValueError("Unequal weights or incorrect normalization")
    return [list(np.flatnonzero(row)) for row in graph]


def identify(inputs, outputs, faces):
    """No wave constraint in the fit. Certify the integer answer and uniqueness."""
    design = np.array(inputs, dtype=np.int64)
    data = np.array(outputs, dtype=np.int64)
    cols = design.shape[1]
    assert sp.Matrix(design).to_DM().rank() == cols
    guess = np.linalg.lstsq(design, data.reshape(len(data), -1), rcond=None)[0]
    assert np.abs(guess).max() < 10**9 and np.abs(design).max() <= 6
    coefficients = np.rint(guess).astype(np.int64).T.reshape(4, len(faces), cols)
    assert np.array_equal(design @ coefficients.reshape(-1, cols).T, data.reshape(len(data), -1))
    impulses = coefficients[:, :, 1-len(faces):]
    reconstructed = infer(impulses)
    assert [sorted(f) for f in faces] == reconstructed
    response = responses(reconstructed)
    assert np.array_equal(impulses, response[:, :, :-1]-response[:, :, -1:])
    return coefficients


def predict(near, atlas, books, data, measured, coefficients, withdraw, stats):
    rings, _, index = atlas
    baseline = data.copy()
    baseline[1-len(rings):] = [0]*(len(rings)-1)
    silent = coefficients @ baseline
    stored = coefficients @ data
    pulse = stored-silent
    assert not (pulse[:2] % 2).any()
    single = stored.copy()
    single[2:] += pulse[:2]//2
    expected = stored if withdraw else single
    assert np.array_equal(expected, measured)
    stats["means"] += expected.size
    stats["affected"] += int(np.count_nonzero(expected-silent))
    stats["changed_by_return"] += int(np.count_nonzero(single-stored))
    for i, log in enumerate(books):
        a, b = [index[i, j] for j in near[i][:2]]

        def shift(values):
            delta = values[2, a]*len(rings[b])-values[2, b]*len(rings[a])
            return int(np.sign(delta))

        count = list(reader.calibrate(log))[9]
        for name, result in (("withdraw", stored), ("single", single), ("silent", silent),
                             ("reversed", 2*silent-expected)):
            allowed = reader.comparison(log[10].reply, log[0].reply.word, count, shift(result))
            stats[name+"_different"] += shift(result) != shift(expected)
            stats[name+"_excluded"] += not allowed
            if result is expected:
                assert allowed


def collect():
    if not __debug__:
        raise RuntimeError("Enable the settlement checks")
    near = neighbours(1)
    atlas = reader.surface(near)
    inputs, outputs = [], []
    pages, payloads, journals = sha256(), sha256(), sha256()
    controls = Counter()
    witness = Counter()
    held = {"withdraw": Counter(), "single": Counter()}
    for i in range(320):
        seed = 14900000+i if i < 240 else 14900300+i-240
        h, k, remove = i % 80, min(i//80, 2), i < 240
        books = run(near, seed, h, k, remove)
        if not i:
            for order in range(3):
                assert books == run(near, seed, h, k, remove, order)
        plain, count = trial.custody(books, near, payloads)
        assert count == 54720
        pages.update(encoded(plain))
        journals.update(sha256(repr(books).encode("ascii")).digest())
        sign, x, y = read(near, atlas, books, h, k)
        work(near, books, h, k, sign, remove, controls)
        observed, difference = zero_variance(atlas[1], x, y)
        assert observed == [-v*remove for v in difference]
        witness["compensated" if remove else "single"] += sum(bool(v) for v in observed)
        if i < 160:
            inputs.append(x)
            outputs.append(y)
            if i == 159:
                coefficients = identify(inputs, outputs, atlas[1])
            continue
        predict(near, atlas, books, x, y, coefficients, remove, held["withdraw" if remove else "single"])
    graph = infer(coefficients[:, :, 1-len(atlas[1]):])
    return dict(held, rank=coefficients.shape[2], links=sum(map(len, graph))//2, nonzero=witness,
                pages=pages.hexdigest(), traffic=payloads.hexdigest(),
                work=[[t, sign, count] for (t, sign), count in sorted(controls.items())],
                journals=journals.hexdigest())


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
