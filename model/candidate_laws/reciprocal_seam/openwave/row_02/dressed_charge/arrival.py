"""An intact star at the second receiver, with a bound on all excluded occupations."""

import argparse
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import permutations
from math import ceil, exp, lgamma, log, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import sparse
from scipy.special import jv
from scipy.stats import binom

from . import screening as source

WORDS = sorted(set(permutations((5, 1, 1, 1, 0, 0))))
START = WORDS.index((5, 1, 1, 1, 0, 0))
FINISH = WORDS.index((1, 5, 0, 0, 1, 1))
RECORDS = 18
PANELS = 12


def colour_loader():
    """Prepare both colour channels from sharp singles with a single common field."""
    mesh = source.loop_phase.level1_chart()
    _, gradient, _ = mesh.matrices()
    arms = ("000", "100", "010", "110", "011", "111")
    moves = ((10, 13), (8, 11))
    out = {}
    writes = None
    for arm in arms:
        stocks = {8: 2, 10: 6, 11: 0, 13: 1, 36: 3}
        rounds = [moves]
        rounds += [((10, other),) if bit == "1" else ()
                   for bit, other in zip(arm, (36, 11, 36), strict=True)]
        rounds.append(moves)
        history = []
        for batch in rounds:
            kick = list(mesh.zero())
            for a, b in batch:
                term = source.swap_term(stocks[a], stocks[b])
                kick[mesh.seams.index((a, b))] = F(term.flux)
                stocks[a], stocks[b] = term.left, term.right
            history.append(tuple(kick))
        if writes is None:
            writes = history
        source._check(history == writes and (stocks[10], stocks[11]) == (6, 0), "loader tag")
        out[tuple(stocks[a] for a in (13, 8, 36))] = (-1)**arm.count("1")
    source._check(len(out) == 6 and sum(out.values()) == 0, "colour parity")

    h = source.loop_phase.H
    add = source.loop_phase.add
    initial = tuple(F(int(v)) for v in -gradient[:, 10])
    target = add(initial, mesh.kick(mesh.seams.index((8, 11)), 8, 1))
    face = [h*c/a for c, a in zip(mesh.curl(target), mesh.area, strict=True)]
    e, b = target, face
    for kick in reversed(writes):
        pre = list(e)
        for value, boundary in zip(b, mesh.faces, strict=True):
            for seam, sign in boundary:
                pre[seam] -= h*sign*value
        b = [v + h*c/a for v, c, a in zip(b, mesh.curl(pre), mesh.area, strict=True)]
        e = add(pre, kick, -1)
    divergence = gradient.astype(int).T
    np.testing.assert_array_equal(divergence @ np.array(e), divergence @ np.array(target))
    source._check(sum(a*v for a, v in zip(mesh.area, b, strict=True)) == 0, "face zero mode")
    for kick in writes:
        e, b = mesh.step(add(e, kick), b)
    source._check(e == target and b == face, "loader field")
    return out, writes


@dataclass
class Device:
    exchange: sparse.csr_matrix
    diagonal: np.ndarray
    coupling: np.ndarray
    frequencies: np.ndarray


def swaps(sign):
    """Compress the three colours to their symmetric or determinant vector."""
    if sign not in (-1, 1):
        raise ValueError("Choose the colour parity ±1")
    out = np.zeros((60, 60))
    for k, word in enumerate(WORDS):
        for edge, (a, b) in enumerate(source.TREE):
            dest, _ = source.swap(word, edge)
            moving = (word[a] == 1) != (word[b] == 1)
            odd = word[a] == word[b] == 1 or (moving and word[a+1:b].count(1) % 2)
            out[k, k] += 0.5
            out[k, WORDS.index(dest)] -= 0.5 * (sign if odd else 1)
    np.testing.assert_array_equal(out, out.T)
    return sparse.csr_matrix(out)


def device(sign):
    mesh = source.loop_phase.level1_chart()
    c, _, area = mesh.matrices()
    m = c / np.sqrt(area)
    lam, u = np.linalg.eigh(m.T @ m)
    lam, u = lam[1:], u[:, 1:]
    theta = 2 * np.arcsin(np.sqrt(lam) / 6)
    nu, omega = 3 * theta, 3 * np.sin(theta)
    modes = m @ u / np.sqrt(36 * lam * omega)
    sites = source.enrolled(1)[2]
    d = np.zeros((6, 5))
    kicks = []
    for edge, (a, b) in enumerate(source.TREE):
        d[a, edge], d[b, edge] = 1, -1
        link = mesh.seams.index(tuple(sorted((sites[a], sites[b]))))
        kicks.append(modes[link] * (1 if sites[a] < sites[b] else -1))
    charges = np.array(source.CHARGE_THIRDS)[WORDS]
    e = np.rint(charges @ np.linalg.pinv(d).T)
    np.testing.assert_array_equal(e @ d.T, charges)
    z = e @ kicks
    np.testing.assert_allclose(z[[START, FINISH]], 0, atol=1e-14)
    diagonal = (e**2).sum(axis=1)/36 + z**2 @ (nu - omega)
    g = z * nu

    # Start with the three driving directions, then add a block per power of nu.
    basis = np.empty((len(nu), 0))
    block = g.T.copy()
    while basis.shape[1] < len(nu):
        for _ in range(2):
            block -= basis @ (basis.T @ block)
        vectors, _, _ = np.linalg.svd(block, full_matrices=False)
        new = vectors[:, :min(3, len(nu) - basis.shape[1])]
        basis = np.column_stack((basis, new))
        block = new * nu[:, None]
    np.testing.assert_allclose(basis.T @ basis, np.eye(len(nu)), atol=1e-13)
    freq = basis.T @ (nu[:, None] * basis)
    depth = np.arange(len(nu)) // 3
    np.testing.assert_allclose(freq[abs(depth[:, None] - depth) > 1], 0, atol=1e-13)
    np.testing.assert_allclose((g @ basis)[:, 3:], 0, atol=1e-13)
    return Device(swaps(sign), diagonal, g @ basis[:, :3], freq)


def fock(grade, freq):
    """Return the retained matrices and their complete one-grade residual blocks."""
    words = [()]
    ends = [1]
    for k in range(1, grade + 2):
        for a in range(min(len(freq), 3*k)):
            old = k - 1 - a // 3
            start = ends[old - 1] if old else 0
            words.extend(w + (a,) for w in words[start:ends[old]] if not w or w[-1] <= a)
        ends.append(len(words))
    index = {w: k for k, w in enumerate(words)}
    size = ends[-2]

    def entries():
        for k, word in enumerate(words[:size]):
            for a in set(word):
                prefix = list(word)
                prefix.remove(a)
                for b in range(max(0, 3*(a//3 - 1)), min(len(freq), 3*(a//3 + 2))):
                    dest = tuple(sorted([*prefix, b]))
                    yield index[dest], k, sqrt(word.count(a) * dest.count(b)) * freq[b, a]

    def matrix(data):
        rows, cols, values = zip(*data, strict=True)
        return sparse.csr_matrix((values, (rows, cols)), shape=(len(words), size))

    terms = [matrix(entries())]
    for a in range(3):
        raise_a = matrix((index[tuple(sorted([*w, a]))], k, sqrt(w.count(a) + 1))
                         for k, w in enumerate(words[:size]))
        terms.append(sparse.vstack([raise_a[:size] + raise_a[:size].T, raise_a[size:]], format="csr"))
    projected = [op[:size] for op in terms]
    residual = [op[size:, ends[-3]:] for op in terms]
    return projected, residual


def gram(boundary, residual, g):
    """Gram matrix of the omitted amplitudes, ten material words at a time."""
    number, *ladder = residual
    n = len(boundary)
    out = np.zeros((n, n))
    for start in range(0, 60, 10):
        slab = boundary[:, :, start:start+10].transpose(1, 2, 0)
        x = slab.reshape(number.shape[1], 10*n)
        y = (number @ x).reshape(number.shape[0], 10, n)
        for k, op in enumerate(ladder):
            y += (op @ x).reshape(y.shape) * g[None, start:start+10, k, None]
        y = y.reshape(-1, n)
        out += y.T @ y
    return out


def evolve(bench, blocks, grade, gain, source_id, target_id):
    """Vacuum endpoint and integrated residual estimates for each time panel."""
    (number, *ladder), residual = blocks
    g = bench.coupling
    largest = np.linalg.norm(g, axis=1).max()
    a = (pi*grade + bench.diagonal.max() + 2*largest*sqrt(grade) + 5*gain)/2
    matter = gain*bench.exchange + sparse.diags(bench.diagonal - a)

    def apply(x):
        y = number @ x + (matter @ x.T).T
        for k, op in enumerate(ladder):
            y += (op @ x) * g[:, k]
        return y/a

    tau = RECORDS/3
    n = ceil(1.7*a*tau + 36)
    x = np.zeros((number.shape[0], 60))
    x[0, source_id] = 1
    old = np.zeros_like(x)
    boundary = np.empty((n, residual[0].shape[1], 60))
    endpoint = np.empty(n)
    for k in range(n):
        endpoint[k] = x[0, target_id]
        boundary[k] = x[-boundary.shape[1]:]
        x, old = (2 if k else 1)*apply(x) - old, x
    source._check(np.linalg.norm(x) < 1.00001, "unstable Chebyshev expansion")
    overlap = gram(boundary, residual, g)

    order = np.arange(n)
    factors = 2*(-1j)**order
    factors[0] = 1
    width = tau/PANELS
    nodes, weights = leggauss(32)
    times = (width*(np.arange(PANELS)[:, None] + (nodes+1)/2)).ravel()
    coeff = factors * jv(order, a*times[:, None])
    norm2 = ((coeff @ overlap) * coeff.conj()).sum(axis=1).real
    rms2 = norm2.reshape(PANELS, -1) @ (weights/2)
    amplitude = (factors * jv(order, a*tau)) @ endpoint
    tail = 2*exp(n*log(a*tau/2) - lgamma(n+1)) / (1 - a*tau/(2*n+2))
    r = pi*grade + sqrt(grade+1)*largest
    quadrature = 2*r**2*exp(64*log(a*width) - lgamma(65))
    source._check(min(rms2) >= -1e-14, "negative integrated residual")
    bounds = width*(np.sqrt(np.maximum(0, rms2) + quadrature) + r*tail)
    return abs(amplitude), tail, bounds


def arrival(sign, gain=1, grade=6):
    if not 0 < gain <= 1 or grade not in (5, 6, 7):
        raise ValueError("Use gain in (0,1] and integer grade 5, 6 or 7")
    bench = device(sign)
    blocks = fock(grade, bench.frequencies)
    amp, tail, forward = evolve(bench, blocks, grade, gain, START, FINISH)
    other, _, reverse = evolve(bench, blocks, grade, gain, FINISH, START)
    np.testing.assert_allclose(amp, other, rtol=0, atol=1e-12)
    error = tail + forward @ reverse.cumsum()[::-1]
    return float(max(0, amp - error)**2), float(min(1, amp + error)**2)


def report(grade):
    colour_loader()
    source.prepare()
    for sign, n, threshold in ((-1, 1_500_000, 5), (1, 1_000, 10)):
        ordinary = arrival(sign, grade=grade)
        control = arrival(sign, gain=0.5, grade=grade)
        miss = binom.cdf(threshold - 1, n, ordinary[0])
        false_alarm = binom.sf(threshold - 1, n, control[1])
        print("Parity", sign, "unit", ordinary, "half", control)
        print("Heralds", n, "threshold", threshold, "miss", miss, "false alarm", false_alarm)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grade", type=int, choices=(5, 6, 7), default=6)
    report(parser.parse_args().grade)
