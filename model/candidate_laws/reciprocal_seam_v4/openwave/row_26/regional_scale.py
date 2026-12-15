"""How large a modular slope can a stationary ordered triple support?"""

from functools import lru_cache
import json
from pathlib import Path
import numpy as np
from flint import acb_mat, arb, ctx
from . import ordered_reference as ref, steady_window as w

OUT = Path(__file__).with_suffix(".json")
MODES = (
    ("000001", 100000),
    ("000001", -146825),
    ("001122", -217173),
)
LOW = "0.57861810"
HIGH = "0.57861815"
UNIT = 10**10
# A separating functional, rounded inward on each of the three pair signs.
DUAL = (-10922644151, -1819117254, 43281233432, 39573451565, -4855247706)


def target(beta):
    k = arb(3).sqrt() / 2
    u = (-3 * beta / 2).exp()
    a = 8 * u * (k * beta).cosh()
    z = 10 + 2 * a + u * u
    p = (a + u * u) / z
    d = -16 * k * u * (k * beta).sinh() / z
    return [p, p, p, d, u * u / z, arb(1)]


def combination():
    entries = []
    for word, c in MODES:
        eye, h, obs = ref.support(tuple(map(int, word)))
        (v,) = ref.traces(eye, h, obs[:6], (c,), rounds=630)
        entries.append(v)
    entries.append([arb(i) / 14 for i in (5, 6, 7, -6, 0, 14)])  # steady-frame V
    entries.append([arb(i) / 18 for i in (9, 12, 3, 0, 2, 18)])  # minus mode
    entries.append([arb(1) / 3] * 3 + [arb(0), arb(1) / 27, arb(1)])
    return acb_mat(entries).transpose()


@lru_cache(maxsize=1)
def certificate():
    with ctx.workprec(1024):
        a = combination()
        assert abs(a.det()) > arb("1e-9")
        ans = {}
        for name, beta in [("ball", arb.pi() ** 2 / 20), ("edge", arb(LOW))]:
            b = acb_mat([[x] for x in target(beta)])
            z = a.solve(b)
            assert all(
                z[j, 0].real > arb("0.00000004") and z[j, 0].real.rad() < arb("1e-22")
                for j in range(6)
            )
            ans[name] = [float(z[j, 0].real) for j in range(6)]
        return ans


def odd(i, j):
    p = list(range(6))
    p[i], p[j] = p[j], p[i]
    x = np.zeros((2, 720), dtype=object)
    x[0, 0] = 1
    x[0, w.LOC[tuple(p)]] = -1
    return x


def functional(dual=DUAL):
    # 6 times each effect before B. D is T23's ordered correction at 2.
    left, r, f = (odd(*ij) for ij in [(1, 2), (2, 3), (1, 3)])
    d = w.twice(left, 2) - left - f
    alt = np.zeros_like(left)
    for y in ((1, 2, 3), (2, 3, 1), (3, 1, 2)):
        alt[0, w.LOC[(0, *y, 4, 5)]] = 1
        alt[0, w.LOC[(0, *y[::-1], 4, 5)]] = -1
    h = sum(
        c * a
        for c, a in zip(dual[:5], (3 * left, 3 * r, 3 * f, 3 * d, alt), strict=True)
    )
    if len(dual) == 6:
        h[0, 0] += 6 * dual[5]
    return w.twice(w.twice(h, 3), 1)  # pull through A, multiply by 4


def projected(dual=DUAL):
    # Integer numerator of the complete positive 240-sweep filter.
    p = w.s.filters()[1]
    h = functional(dual)
    u = h * int(p[p.degree()])
    for t in range(1, p.degree() + 1):
        u = w.cycle(u) + h * (int(p[p.degree() - t]) << (5 * t))
    scale = 24 * UNIT * int(p(1)) * 32 ** p.degree()
    return u, scale


def block(u):
    words = w.s.WORDS
    words = words[((words == 0).sum(1) == 2) & ((words == 1).sum(1) == 2)]
    ids = w.s.index(words)
    blocks = np.zeros((2, 90, 90), dtype=object)
    for j, g in enumerate(w.GROUP):
        # Columns are input words. A permutation carries slot i to g[i].
        a = np.searchsorted(ids, w.s.index(words[:, np.argsort(g)]))
        blocks[:, a, np.arange(90)] += u[:, j, None]
    return blocks


def positive(dual=DUAL):
    u, scale = projected(dual)
    a, b = block(u)
    assert np.array_equal(a, a.T) and np.array_equal(-b, b.T)
    if len(dual) == 5 or dual[5] == 0:
        assert not any(a.sum(1)) and not any(b.sum(1))
        # Augment by a positive multiple of the symmetric-line projector.
        a = 90 * a + scale
        b = 90 * b
        scale *= 90

    def normalized(x):
        return np.array(x / scale, dtype=float)

    mat = normalized(a) + 1j * normalized(b)
    # Only choose an integer preconditioner numerically. Its correctness
    # and positivity of the original matrix are certified by exact products.
    lam, vec = np.linalg.eigh(mat)
    assert lam[0] > 0
    z = (vec * (2**26 / np.sqrt(lam))) @ vec.conj().T
    re, im = (np.rint(y).astype(np.int64).astype(object) for y in (z.real, z.imag))
    first = a @ re - b @ im
    second = b @ re + a @ im
    x = re.T @ first + im.T @ second
    y = re.T @ second - im.T @ first
    assert np.array_equal(x, x.T) and np.array_equal(y, -y.T)
    residual = 2 * x.diagonal() - (abs(x) + abs(y)).sum(1)
    assert min(residual) > 0
    return min(residual) / (scale * 2**52)


def upper():
    # On a Gibbs reference, after removing a strictly positive factor,
    # the dual expectation decreases for every nonnegative beta.
    a, b, c = sum(DUAL[:3]), DUAL[3], DUAL[4]
    assert b > 0 and a + c > 0
    with ctx.workprec(128):
        gap = (
            sum(z * x for z, x in zip(DUAL, target(arb(HIGH))[:5], strict=True)) / UNIT
        )
        assert gap < arb("-8e-9")
    return positive()


def report():
    return dict(
        modes=MODES,
        weights=certificate(),
        bounds=[LOW, HIGH],
        functional=DUAL,
        scale=UNIT,
    )


if __name__ == "__main__":
    upper()
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
