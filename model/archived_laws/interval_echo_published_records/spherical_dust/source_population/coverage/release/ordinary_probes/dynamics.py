"""Native free source and test-load flight with controlled finite-volume errors."""

from collections import deque
from itertools import combinations
from math import factorial, sqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply
from scipy.special import jv

from model.candidate_laws.contrast_memory_spherical_v1 import law

TIMES = (1 / 256, 1 / 64, 1 / 16, 1 / 8)
RADIUS = 6


def distances(car, origins):
    queue = deque(origins)
    result = np.full(car.n, -1)
    result[list(queue)] = 0
    while queue:
        u = queue.popleft()
        for v in car.neighbours[u]:
            if result[v] < 0:
                result[v] = result[u] + 1
                queue.append(v)
    assert min(result) == 0
    return result


def layout(car, digits):
    facing = [digit[0] for digit in digits]
    rails = {v for digit in digits for v in digit[:2]}
    local = [
        min(
            v
            for v in car.neighbours[a]
            if v not in rails and rails.intersection(car.neighbours[v]) == {a}
        )
        for a in facing
    ]
    shell = distances(car, facing)
    owners = {v // 12 for v in facing}
    exterior = min(
        (v for v in range(car.n) if v // 12 not in owners), key=lambda v: (shell[v], v)
    )
    return sorted(rails), local + [exterior], shell


def boundary_errors(car, sites, starts, t):
    """Integrated outgoing norm majorant for one labelled coordinate and each start."""
    local = {v: i for i, v in enumerate(sites)}
    neighbors = [[local[w] for w in car.neighbours[v] if w in local] for v in sites]
    outside = [len(car.neighbours[v]) - len(nbr) for v, nbr in zip(sites, neighbors)]
    K = 22
    tail = (3 * t) ** (K + 2) / factorial(K + 2) / (1 - 3 * t / (K + 3))
    bounds = []
    for v in starts:
        walks = [int(i == local[v]) for i in range(len(sites))]
        bound = tail
        for k in range(K + 1):
            count = sum(n * w for n, w in zip(outside, walks))
            bound += count * (t / 2) ** (k + 1) / factorial(k + 1)
            walks = [sum(walks[w] for w in nbr) for nbr in neighbors]
        bounds.append(bound * (1 + 1e-13))
    return max(bounds, default=0.0)


class Sector:
    """Principal restriction at full native degree, with equal doubles unordered."""

    def __init__(self, car, source_sites, sensor, m, kappa):
        self.car = car
        self.kappa = kappa
        n = car.n
        self.m = m
        has_probe = sensor is not None
        probe_sites = (
            np.flatnonzero(distances(car, [sensor]) <= RADIUS)
            if has_probe
            else np.array([n])
        )
        self.probe_sites = probe_sites
        self.source_words = list(combinations(source_sites, m))
        self.rank = {word: i for i, word in enumerate(self.source_words)}
        words = np.array(self.source_words, dtype=np.int32).reshape(len(self.rank), m)
        valid = np.ones((len(words), len(probe_sites)), dtype=bool)
        for column in words.T:
            valid &= column[:, None] != probe_sites
        self.s, self.p = np.nonzero(valid)
        size = len(self.s)
        self.s = self.s.astype(np.int32)
        self.p = self.p.astype(np.int32)
        self.index = np.full(valid.shape, -1, dtype=np.int32)
        here = np.arange(size, dtype=np.int32)
        self.index[self.s, self.p] = here
        self.pmap = np.full(n + 1, -1, dtype=np.int32)
        self.pmap[probe_sites] = np.arange(len(probe_sites))
        # 'n' represents the service-store branch; it has no active contacts.
        touching = np.zeros((n + 1, n + 1), dtype=bool)
        edges = np.asarray(car.seams)
        touching[edges[:, 0], edges[:, 1]] = touching[edges[:, 1], edges[:, 0]] = True
        degree = np.r_[car.degree, 0]
        p = probe_sites[self.p]
        doubles = [column[self.s] for column in words.T]
        diagonal = degree[p].astype(float) / 2
        for d in doubles:
            diagonal += degree[d] / 2 - (4 * kappa + 0.5) * touching[d, p]
        if m == 2:
            a, b = doubles
            diagonal -= (8 * kappa + 1) * touching[a, b]
        nbrs = np.full((n + 1, 6), n, dtype=np.int32)
        for v in range(n):
            nbrs[v, : len(car.neighbours[v])] = car.neighbours[v]
        single_rank = np.full(n + 1, -1, dtype=np.int32)
        single_rank[source_sites] = np.arange(len(source_sites))
        if m == 2:
            pair_rank = np.full((n + 1, n + 1), -1, dtype=np.int32)
            pair_rank[words[:, 0], words[:, 1]] = pair_rank[
                words[:, 1], words[:, 0]
            ] = np.arange(len(words))
        rows, cols = [], []

        def moves(sr, pc, valid_move):
            use = valid_move & (sr >= 0) & (pc >= 0)
            target = self.index[sr[use], pc[use]]
            assert np.all(target >= 0)
            rows.append(target)
            cols.append(here[use])

        for i, d in enumerate(doubles):
            for v in nbrs[d].T:
                dst = single_rank[v] if m == 1 else pair_rank[v, doubles[1 - i]]
                # Exchanging the two unlike loads also moves the singly occupied port.
                pc = np.where(v == p, self.pmap[d], self.p)
                moves(dst, pc, v != n)
        if has_probe:
            for v in nbrs[p].T:
                ok = v != n
                for d in doubles:
                    ok &= v != d
                moves(self.s, self.pmap[v], ok)
        if cols:
            off = sparse.csr_matrix(
                (
                    np.full(sum(map(len, rows)), -0.5),
                    (np.concatenate(rows), np.concatenate(cols)),
                ),
                shape=(size, size),
            )
            assert (off != off.T).nnz == 0
        else:
            off = sparse.csr_matrix((size, size))
        self.H = (off + sparse.diags(diagonal, format="csr")).tocsr()
        self.lo = -kappa * (8 * int(m == 2) + 4 * m * has_probe)
        self.hi = 6 * (m + has_probe)

    def column_checks(self, starts, sensor):
        """Sum the original 99-state seam operators on hand-indexed configurations."""
        h0, h1 = law.local_term_parts()
        h = h0 + self.kappa * h1
        assert np.max(abs(h[9:, :9])) < 2e-12
        np.testing.assert_allclose(h[:9, :9], law.seam_term(self.kappa), atol=5e-14)
        H = self.H.tocsc()
        indices = {self.index[self.rank[w], self.pmap[sensor]] for w in starts}
        indices.update(np.linspace(0, H.shape[0] - 1, 7, dtype=int))
        for col in indices:
            word = self.source_words[self.s[col]]
            p = self.probe_sites[self.p[col]]
            load = {d: 2 for d in word}
            if p != self.car.n:
                load[p] = 1
            bonds = {
                tuple(sorted((d, v))) for d in load for v in self.car.neighbours[d]
            }
            diag = -self.kappa * sum(self.car.degree[d] * z**2 for d, z in load.items())
            expected = {}
            for a, b in bonds:
                u, v = load.get(a, 0), load.get(b, 0)
                c = 3 * u + v
                diag += h[c, c]
                if u == v:
                    continue
                dc = tuple(sorted(b if i == a else a if i == b else i for i in word))
                dp = b if p == a else a if p == b else p
                if dc in self.rank and self.pmap[dp] >= 0:
                    j = self.index[self.rank[dc], self.pmap[dp]]
                    expected[j] = h[3 * v + u, c]
            expected[col] = diag
            actual = dict(
                zip(
                    H.indices[H.indptr[col] : H.indptr[col + 1]],
                    H.data[H.indptr[col] : H.indptr[col + 1]],
                )
            )
            assert all(
                abs(actual.get(j, 0) - expected.get(j, 0)) < 2e-12
                for j in actual.keys() | expected.keys()
            )

    def evolution(self, starts, sensor, check=False):
        indices = self.index[[self.rank[w] for w in starts], self.pmap[sensor]]
        assert min(indices) >= 0
        initial = np.zeros((self.H.shape[0], len(starts)))
        initial[indices, np.arange(len(starts))] = 1
        if self.hi == self.lo:
            return {t: initial for t in TIMES}, 0, 0.0
        mid, radius = (self.hi + self.lo) / 2, (self.hi - self.lo) / 2
        z = radius * max(TIMES)
        order = int(z) + 2
        while (
            2
            * (z / 2) ** (order + 1)
            / factorial(order + 1)
            / (1 - z / (2 * (order + 2)))
            > 1e-17
        ):
            order += 1
        k = np.arange(order + 1)
        coeff = {
            t: (2 - (k == 0)) * (-1j) ** (k % 4) * jv(k, radius * t) for t in TIMES
        }
        prev = initial
        curr = (self.H @ initial - mid * initial) / radius
        out = {t: c[0] * prev + c[1] * curr for t, c in coeff.items()}
        for j in range(2, order + 1):
            nxt = (2 / radius) * (self.H @ curr - mid * curr) - prev
            for t, c in coeff.items():
                if j % 2:
                    out[t].imag += c[j].imag * nxt
                else:
                    out[t].real += c[j].real * nxt
            prev, curr = curr, nxt
        for t, amplitudes in out.items():
            amplitudes *= np.exp(-1j * t * mid)
            np.testing.assert_allclose(
                amplitudes.conj().T @ amplitudes,
                np.eye(len(starts)),
                atol=8e-12,
                rtol=0,
            )
        discrepancy = 0.0
        if check:
            t = TIMES[1]
            independently = expm_multiply((-1j * t) * self.H, initial[:, 0])
            discrepancy = float(np.linalg.norm(independently - out[t][:, 0]))
            assert discrepancy < 8e-12
        return out, order, discrepancy


def instruments(car, digits, launches, kappa):
    rails, sensors, shell = layout(car, digits)
    allowed = np.flatnonzero(distances(car, rails) <= RADIUS)
    sd = boundary_errors(car, allowed, rails, max(TIMES))
    tables = {x: {} for x in sensors}
    audits = []
    for m, starts in enumerate(([()], [(v,) for v in rails], launches)):
        parked = Sector(car, allowed, None, m, kappa)
        parked.column_checks(starts, car.n)
        held, _, _ = parked.evolution(starts, car.n)
        for x in sensors:
            free = Sector(car, allowed, x, m, kappa)
            free.column_checks(starts, x)
            waves, order, discrepancy = free.evolution(
                starts, x, car.cells == 20 and x == sensors[0] and m == 2
            )
            pd = boundary_errors(car, free.probe_sites, [x], max(TIMES))
            eps = (sqrt(2) if m == 2 else 1) * (m * sd + pd)
            assert 4 * eps < 3e-9
            audits.append(
                dict(
                    port=x,
                    doubles=m,
                    dimension=free.H.shape[0],
                    degree=order,
                    vector_error=eps,
                    krylov_difference=discrepancy,
                )
            )
            returning = np.flatnonzero(free.p == free.pmap[x])
            live = free.s[returning]
            loc = free.probe_sites[free.p]
            direction = np.where(
                shell[loc] < shell[x],
                0,
                np.where(loc == x, 1, np.where(shell[loc] == shell[x], 2, 3)),
            )
            for t in TIMES:
                table = tables[x].setdefault(t, [])
                flight, store = waves[t], held[t]
                at_x = flight[returning]
                clear = store[live]
                c = np.sum(clear.conj() * at_x, axis=0)
                checkout = (
                    np.sum(abs(clear) ** 2, axis=0) + np.sum(abs(at_x) ** 2, axis=0)
                ) / 2
                for j in range(len(starts)):

                    def pointer(quadrature):
                        return [
                            (checkout[j] + quadrature) / 2,
                            (checkout[j] - quadrature) / 2,
                            1 - checkout[j],
                        ]

                    positions = np.bincount(
                        direction, weights=abs(flight[:, j]) ** 2, minlength=4
                    )
                    table.append(
                        [pointer(c[j].real), pointer(c[j].imag), positions.tolist()]
                    )
            del free, waves, flight, store, clear, at_x
    return rails, sensors, tables, audits
