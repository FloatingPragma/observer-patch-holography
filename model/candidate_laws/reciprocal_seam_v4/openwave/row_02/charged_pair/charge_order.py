"""Neutral permutations read through one negative charge and two local phases."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm, null_space, schur
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from . import donor_turn as turns

WIDTH = .0003


def place(s, x, y):
    """Transpose the endpoints by whole bookings. Return all intermediate labels."""
    a, b = sorted((x, y))
    loc = np.arange(len(s.words))
    for j in (*range(a, b), *range(b-2, a-1, -1)):
        loc = s.swaps[j, loc]
    return loc


def detector(s, i, parked=False):
    """One charged splitter. Return the receiver and its conditional swaps."""
    j = i+1 if i < 8 else i-1
    pos = np.argmax(np.array(s.words) == 5, axis=1)
    link = min(i, j)
    move = s.swaps[link]
    swap = np.where((pos == i) | (pos == j), move, np.arange(len(pos))) if parked else move
    # Joint exchange and electric column at each incoming word.
    g = np.pi/4
    price = s.electric
    d = (price[swap]-price)/2
    w = np.hypot(d, g)
    z = np.exp(-1j*(price+g+d))
    stay = z*(np.cos(w)+1j*d*np.sin(w)/w)
    hop = z*1j*g*np.sin(w)/w
    start = np.flatnonzero(pos == i)
    r = start[0]
    a, b, h = stay[r], stay[swap[r]], hop[r]

    def visit(v):
        return stay[:, None]*v+(hop[:, None]*v)[swap]

    def controlled_swap(v, k):
        if k in (i, j):
            raise ValueError("Need a neutral target outside the charged contact")
        order = place(s, j, k)
        u = visit(v[order])
        u[pos == i] *= -b/a
        u = visit(u)
        u[pos == i] /= h*h-a*b
        u[pos == k] *= np.exp(2j*price[pos == k, None])
        return u[order]

    def read(v, x, y, phase=1):
        if (x == y or i in (x, y) or not {x, y} <= set(range(9))
                or abs(abs(phase)-1) > 1e-12):
            raise ValueError("Invalid pair or charge phase")
        split = np.zeros_like(v)
        split[start] = v[start]
        split = visit(split)
        steps = (y,) if x == j else (x,) if y == j else (x, y, x)
        for k in steps:
            split = controlled_swap(split, k)
        split[pos == j] *= phase*(a/h)**2*abs(h/a)**2
        return (abs(visit(split)[start])**2).sum(axis=0)

    return read, controlled_swap, abs(h)**2


def probe(s, layers):
    singlet = turns.source(s, "across")
    z = (-1)**np.count_nonzero(np.array(s.words)[:, 1:], axis=1)
    v = np.column_stack((singlet, z*singlet, turns.source(s, "product")))
    ops = [csr_matrix(-1j*s._generator(group)) for group in layers]
    for _ in range(3):
        for op in ops:
            v = expm_multiply(op, v)
    transfer, live, parked = [], [], []
    for i in range(9):
        other = [k for k in range(9) if k != i]
        for disabled, target in ((False, live), (True, parked)):
            compare, _, p = detector(s, i, parked=disabled)
            if not disabled:
                transfer.append(p)
            target.append(np.mean([compare(v, x, y) for x, y in combinations(other, 2)], axis=0))
    return dict(transfer=np.round(transfer, 11).tolist(), live=np.round(live, 11).tolist(),
                parked=np.round(parked, 11).tolist())


def decode(record):
    p = np.array(record["transfer"])
    y = np.array(record["live"])
    if (p.shape != (9,) or np.max(abs(p-.5)) >= .001 or np.ptp(p) > 1e-8
            or y.shape != (9, 3) or not np.all((0 <= y) & (y <= 1))):
        raise ValueError("Uncalibrated return")
    gain = 2*p.mean()*(1-p.mean())
    return np.round(28*(1+(y.sum(axis=0)-1)/gain), 7).tolist()


def reduced_spectrum(k, f, layers):
    """Keep the eight neutral seats in order and work at a fixed extremal weight."""
    stocks = list(combinations(range(8), k))
    if k:
        remove = [[set(a) < set(b) for b in stocks] for a in combinations(range(8), k-1)]
        basis = null_space(np.array(remove, float))
    else:
        basis = np.eye(1)
    dim = basis.shape[1]
    assert dim == [1, 7, 20, 28, 14][k]
    perms = []
    for j in range(7):
        flip = [stocks.index(tuple(sorted(2*j+1-i if j <= i <= j+1 else i for i in u)))
                for u in stocks]
        perms.append(basis.T@basis[flip])
    eye = np.eye(9*dim)
    sweep = eye
    for group in layers:
        h = np.diag(np.repeat(-(2*f+3)/36*(np.arange(9) % 2), dim))
        for j in group:
            move = np.zeros_like(eye).reshape(9, dim, 9, dim)
            for x in range(9):
                if x in (j, j+1):
                    move[2*j+1-x, :, x, :] = np.eye(dim)
                else:
                    move[x, :, x, :] = perms[j-int(x < j)]
            h += np.pi/4*(eye-move.reshape(eye.shape))
        sweep = expm(-1j*h)@sweep
    tri, v = schur(sweep, output="complex")
    z = tri.diagonal()/abs(tri.diagonal())
    assert np.linalg.norm(sweep@v-v*z) < 1e-11
    assert np.linalg.norm(v.conj().T@v-eye) < 1e-11
    prob = (abs(v.reshape(9, dim, -1))**2).sum(axis=1)
    return z, prob


def neighbours(f, layers):
    waves = [reduced_spectrum(k, f, layers) for k in range(5)]
    z = np.hstack([w[0] for w in waves])
    profiles = np.hstack([w[1] for w in waves])
    tag = np.repeat([28, 20, 14, 10, 8], [len(w[0]) for w in waves])
    chord = abs(z[:, None]-z)
    assert np.min(chord+np.eye(len(z))) > 8e-7
    assert np.min(abs(chord-WIDTH)) > 1e-8
    ordered = z[np.argsort(np.angle(z))]
    third = min(abs(ordered-np.roll(ordered, 2)))
    assert third > .00035
    i, j = np.where(np.triu(chord < WIDTH, 1))
    contrast = abs(profiles[:, i]-profiles[:, j])
    paired = (tag[i] == 8) & (tag[j] == 8)
    return dict(pairs=len(i), separated_by_tag=int(sum(tag[i] != tag[j])),
                least_site_contrast=round(float(contrast.max(axis=0).min()), 7),
                paired=[dict(chord=round(float(chord[x, y]), 9),
                             sites=profiles[:, [x, y]].T.round(8).tolist())
                        for x, y in zip(i[paired], j[paired], strict=True)])


def read(mounted=False):
    chart, _ = turns.guide.wiring(mounted)
    data = Path(turns.__file__).with_suffix(".json").read_bytes().replace(b"\r\n", b"\n")
    receipt = json.loads(data)
    assert receipt["manifest_sha256"] == chart["manifest_sha256"]
    assert receipt["donor"] == turns.DONOR and receipt["arm"] == list(turns.ARM)
    layers = receipt["joined"]
    panels = []
    for row in receipt["panels"]:
        f = row["field"]
        s = turns.booking([f, -3-f]*5)
        record = probe(s, layers)
        panels.append(dict(field=f, record=record, tag=decode(record),
                           windows=neighbours(f, layers)))
    return dict(manifest_sha256=chart["manifest_sha256"], turn_sha256=sha256(data).hexdigest(),
                chord_width=WIDTH, panels=panels, electron_rest_energy=None)


if __name__ == "__main__":
    turns.guide.push.m.cli(read, __file__)
