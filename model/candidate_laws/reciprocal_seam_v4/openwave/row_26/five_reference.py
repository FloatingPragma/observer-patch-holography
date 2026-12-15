"""A positive periodic reference on the five live Level 2 holders."""

from functools import lru_cache
from itertools import permutations
import json
from math import log
from pathlib import Path

from flint import acb, acb_mat, arb, ctx
import numpy as np

from . import exterior_balance as e, ordered_reference as ref

OUT = Path(__file__).with_suffix(".json")
SITES = (152, 288, 291, 290, 153)
VISITS = (1, 0, 3, 2)  # left indices, starting just after 23
MODES = (
    ((0, 0, 0, 0, 1), (-179350,)),
    ((0, 0, 0, 1, 2), (54729, 100000)),
    ((0, 0, 1, 1, 2), (-103550,)),
)


def columns(stock, centres):
    eye, odd, words = ref.signs(stock)
    x, y, h = odd(1, 2), odd(2, 3), odd(1, 3)
    r = acb_mat([[int(a == b[::-1]) for a in words] for b in words])
    u = r * (eye - acb(1, 1) * x) * (eye - acb(1, 1) * odd(3, 4))
    hermitian = (u + ref.dag(u)) / 2 - acb(0, 1) * (u - ref.dag(u))
    c = x + y + h
    return ref.traces(
        eye,
        hermitian,
        [x, h, acb(0, 2) * (x * y - y * x), c * (2 * c - 3 * eye) / 9, eye, y],
        centres,
    )


@lru_cache(maxsize=1)
def certificate():
    with ctx.workprec(384):
        cols = [col for stock, centres in MODES for col in columns(stock, centres)]
        for col in cols:
            assert abs(col[0] - col[-1]) < arb("1e-20")
        cols.append([arb(1) / 3, arb(1) / 3, arb(0), arb(1) / 27, arb(1)])
        a = acb_mat([v[:5] for v in cols]).transpose()
        assert abs(a.det()) > 0
        b = 2 * arb(2).log() / 3
        k = arb(3).sqrt() / 2
        minus, plus, end = [(-b * x).exp() for x in (arb(3) / 2 - k, arb(3) / 2 + k, 3)]
        z = 10 + 8 * (minus + plus) + end
        p = (4 * (minus + plus) + end) / z
        d = 8 * k * (plus - minus) / z
        w = a.solve(acb_mat([[x] for x in (p, p, d, end / z, 1)]))
        assert all(
            w[i, 0].imag.contains(0)
            and w[i, 0].real > arb(".066")
            and w[i, 0].real.rad() < arb("1e-18")
            for i in range(5)
        )
        return tuple(float(w[i, 0].real) for i in range(5))


def step(psi, j):
    v = psi.reshape((3,) * 5)
    return ((v + 1j * v.swapaxes(j, j + 1)) / (1 + 1j)).ravel()


def modes():
    index = np.arange(243).reshape((3,) * 5)
    for stock, centres in MODES:
        idx = np.array([index[x] for x in sorted(set(permutations(stock)))])

        def column(i):
            v = np.zeros(243, complex)
            v[i] = 1
            return step(step(v, 1), 3).reshape((3,) * 5).T.ravel()[idx]

        u = np.column_stack([column(i) for i in idx])
        vals, basis = np.linalg.eigh((0.5 - 1j) * u + (0.5 + 1j) * u.conj().T)
        for centre in centres:
            (i,) = np.flatnonzero(abs(vals - centre / 1e5) < 1e-5)
            q = np.zeros(243, complex)
            q[idx] = basis[:, i]
            yield q


def triple(v):
    y = v.reshape(3, 27, 3).transpose(1, 0, 2).reshape(27, 9)
    return y @ y.conj().T


def middle():
    w = certificate()
    base = sum(a * triple(v) for a, v in zip(w[:-1], modes(), strict=True))
    rho = w[-1] * np.eye(27, dtype=complex) / 27
    for u, weight in e.frames():
        f = np.kron(np.kron(u, u), u)
        rho += weight * (f @ base @ f.conj().T)
    return rho


def inputs(rho):
    yield "reference", rho
    words = np.indices((3,) * 3).reshape(3, 27)
    for k, s, c in [("sum", 1, True), ("difference", -1, True), ("dephased", 1, False)]:
        _, x = e.shared_pointer.pointer(rho, words, (0, 2), s, c)
        yield k, x


def report():
    rho = middle()
    lab = e.labels("A")
    turn = np.kron(e.end.TURN, e.ONE)
    s = np.arange(27).reshape(3, 3, 3)
    swap = [np.eye(27)[s.swapaxes(i, j).ravel()] for i, j in [(0, 1), (1, 2), (0, 2)]]
    rows = {}
    for name, x in inputs(rho):
        inside = (lab.conj().T @ x @ lab).diagonal().real
        after = turn @ x @ turn.conj().T
        left, c, h = [(1 - np.vdot(t, after).real) / 2 for t in swap]
        match = (1 - h) / 2
        m6 = [3 / 8 - (left + match) / 16, 5 / 16 - c / 16, match]
        m7 = [(3 - left) / 8, (3 - c) / 8]
        rates = [np.dot(m6, [16, 32, 1]) / 49, np.dot(m7, [1, 2]) / 3]
        label = float(inside @ np.repeat(e.VALUES, e.RANKS))
        if name == "reference":
            gains = [
                9 * n * e.BETA / log((1 - r) / r)
                for n, r in zip((49, 24), rates, strict=True)
            ]
        rows[name] = dict(
            labels=e.pack(inside),
            score=e.pack(label),
            matches_6=e.pack(m6),
            matches_7=e.pack(m7),
            flags=e.pack([e.flags(r) for r in rates]),
        )
    return dict(
        holders=list(SITES),
        visits=list(VISITS),
        scale=e.UNIT,
        weights=e.pack(certificate()),
        gains=e.pack(gains),
        records=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
