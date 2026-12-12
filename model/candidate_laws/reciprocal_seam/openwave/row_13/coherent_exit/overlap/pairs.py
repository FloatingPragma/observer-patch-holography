"""Integer lower prices for two rounds of exchanges with a free wait."""

import json
import math
import subprocess
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path

import networkx as nx
import numpy as np

from ..support import require

HERE = Path(__file__).resolve().parent
UNIT = 10**9
CAP = 1000


def chart(g):
    with np.load(HERE.parents[3] / "runs/level1-seed2026120113.npz") as bank:
        n = bank["neighbors"].tolist()
    darts = nx.Graph()
    for a, row in enumerate(n):
        for b in row:
            darts.add_edge((a, b), (b, n[b][(n[b].index(a) + 1) % 3]))
            if b not in g[a]:
                darts.add_edge((a, b), (b, a))
    faces = list(nx.connected_components(darts))
    edges = sorted(g.edges)
    C = np.array(
        [[int((a, b) in f) - int((b, a) in f) for f in faces] for a, b in edges],
        dtype=object,
    )
    return C, [len(f) for f in faces]


class Calendar:
    def __init__(self, g, m):
        import sympy as sp

        C, A = chart(g)
        self.edges = sorted(g.edges)
        D = np.array(
            [[int(a == v) - int(b == v) for a, b in self.edges] for v in g],
            dtype=object,
        )
        require(sp.Matrix(C).rank() == 26 and np.all(D @ C == 0), "curl rank")
        self.factor = math.lcm(*A)
        H = (C * [6 * self.factor // i for i in A]) @ C.T
        self.H = H
        self.P0 = D.T @ m.exact @ D
        self.den = m.den
        require(
            np.array_equal(self.P0 @ self.P0, m.den * self.P0)
            and not np.any(self.P0 @ H)
            and np.trace(self.P0) == 79 * m.den,
            "orthogonal split",
        )
        scale = 10**11
        # The optional eigensolver only supplied fixed guesses for this check.
        lines = json.loads((HERE / "lines.json").read_bytes())
        eig = [line[0] for line in lines]
        require(
            len(eig) == 26
            and eig[0] > scale
            and eig[-1] < 9 * scale
            and all(25 * (b - a) > scale for a, b in zip(eig, eig[1:])),
            "frequency gaps",
        )
        vecs = []
        for ev, *hint in lines:
            v = np.array(hint, dtype=object)
            n = v @ v
            err = scale * (H @ v) - self.factor * ev * v
            require(
                n > 0 and err @ err * 10**16 < n * (scale * self.factor) ** 2,
                "trial residual",
            )
            vecs.append(v)
        self.V = np.stack(vecs)
        self.norm = np.sum(self.V * self.V, axis=1)
        self.cache = {}

    def band(self, pulse, wait):
        """Return lower part and signed coefficients on each edge in billionths."""
        key = (pulse, wait)
        if key not in self.cache:
            u = np.zeros(len(self.edges), dtype=object)
            for j, x in pulse:
                u[j] = x
            if wait is None:
                mid = self.P0 @ u
                offset = mid * UNIT // self.den
                # Project onto the 26 certified trial lines. The *operator*
                # error on each line is below 26e-8.
                alpha = self.V @ u
                coeff = (UNIT * self.V * alpha[:, None] // self.norm[:, None]).T
                radius = 26 * (260 * sum(abs(u)) + 1)
            elif wait == 1:
                t = 18 * self.factor
                offset = UNIT * (t * u - self.H @ u) // t
                radius = 0
                coeff = np.zeros((105, 26), dtype=object)
            elif wait == 0:
                offset = u * UNIT
                radius = 0
                coeff = np.zeros((105, 26), dtype=object)
            else:
                raise ValueError("unsupported wait")
            self.cache[key] = list(zip(offset.tolist(), coeff.tolist())), radius
        return self.cache[key]


def possible(rows, cap):
    """Include every disjoint choice, allowing savings on the same round."""
    rows = sorted(rows)

    def rec(choices, spent, previous):
        yield spent, previous
        for j, (v, e, mask) in enumerate(choices):
            if spent + v > cap:
                break
            tail = [z for z in choices[j + 1 :] if not z[2] & mask]
            yield from rec(tail, spent + v, previous + (e,))

    yield from rec(rows, 0, ())


def change(q, moves, probe):
    out = q.copy()
    for a, b in moves:
        x, y = out.pop(a, None), out.pop(b, None)
        if y is not None:
            out[a] = y
        if x is not None:
            out[b] = x
        if a == probe:
            probe = b
        elif b == probe:
            probe = a
    return out, probe


def cases(g, m, r, c, waits):
    r0 = F(r["residual_radius"])
    edge_ids = {e: i for i, e in enumerate(c.edges)}
    masks = {e: (1 << e[0]) | (1 << e[1]) for e in c.edges}
    # Initial q lists are the 81 possible charge readings at the ten occupied sites.
    for j, row in enumerate(r["rows"]):
        q = dict(zip(r["sites"], row["q"]))
        pots = [sum(int(m.exact[a, t]) * v for a, v in q.items()) for t in g]
        grad = [F(pots[a] - pots[b], m.den) for a, b in c.edges]

        def low(i, d):
            return (UNIT * (d * d + 2 * d * grad[i] - 2 * r0 * abs(d)) / 18) // 1

        table = [[low(i, d) for d in range(-4, 5)] for i in range(len(c.edges))]

        def candidates(occ, probe, band=None):
            for e in c.edges:
                a, b = e
                if a not in occ and b not in occ:
                    continue
                if probe not in e and occ.get(a) == occ.get(b):
                    continue
                i = edge_ids[e]
                d = occ.get(b, 0) - occ.get(a, 0)
                cost = table[i][d + 4]
                if band is None:
                    yield cost, e, masks[e]
                else:
                    table2, err = band
                    offset, coeff = table2[i]
                    mid = 9 * cost + d * offset - abs(d) * err + min(0, d)
                    yield [a, b, mid, *[d * z for z in coeff]]

        for cost, moves in possible(candidates(q, r["sites"][-1]), CAP):
            new, probe = change(q, moves, r["sites"][-1])
            pulse = tuple(
                sorted(
                    (edge_ids[a, b], q.get(b, 0) - q.get(a, 0))
                    for a, b in moves
                    if q.get(b, 0) != q.get(a, 0)
                )
            )
            for wait in waits:
                band = c.band(pulse, wait)
                options = list(candidates(new, probe, band))
                key = [
                    3 * a + (0, 1, -3).index(new[a])
                    for a in sorted(set(new) - {probe}) + [probe]
                ]
                yield j, 9 * (CAP - cost), key, options


def compile_check(target):
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-Wall",
            "-Wextra",
            str(HERE / "match.cpp"),
            "-o",
            str(target),
        ],
        check=True,
    )


def second(program, bookings):
    """Each accepted word keeps a mask of all possible source assignments."""
    lines = []
    for j, cap, key, options in bookings:
        require(
            0 <= cap < 10**14 and all(abs(z) < 10**14 for row in options for z in row),
            "int64 bound",
        )
        lines.append(" ".join(map(str, [j, cap, len(options), *key])))
        lines.extend(" ".join(map(str, row)) for row in options)
    data = ("\n".join(lines) + "\n").encode()
    report = subprocess.check_output([str(program)], input=data)
    head, buf = report.split(b"\n", 1)
    count, accepted, n = map(int, head.split())
    require(len(buf) == 21 * n, "terminal size")
    return dict(triangle_pass=count, admissible_upper=accepted, terminal_records=n), buf


def separated(g, buf):
    """Group the nine by occupied addresses alone, with a separate probe."""
    out = defaultdict(dict)
    for i in range(0, len(buf), 21):
        raw = buf[i : i + 10]
        key = tuple(x // 3 for x in raw)
        out[key][tuple((0, 1, -3)[x % 3] for x in raw[:9])] = int.from_bytes(
            buf[i + 10 : i + 21], "little"
        )
    links = {v: set(g[v]) for v in g}
    for key, qs in out.items():
        core = set(key[:9])
        seen = {key[0]}
        frontier = {key[0]}
        while frontier:
            frontier = set.union(*(links[v] for v in frontier)) & (core - seen)
            seen |= frontier
        if seen != core:
            yield key, qs
