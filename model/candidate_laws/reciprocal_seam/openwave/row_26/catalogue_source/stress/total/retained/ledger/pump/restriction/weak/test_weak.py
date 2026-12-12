"""Independent replay of signed strokes and activation."""

from fractions import Fraction as Q
import json
from math import sqrt, log, exp
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.restriction.weak import (
    read as m,
)


def test_minimum_and_paid_words():
    study = m.run()
    assert study == json.loads((m.HERE / "readings.json").read_text())
    p, C, _ = m.pump.chart()
    edges = [(t[0], t[3]) for t in p["taps"]]
    stock = {k: 4 for pair in edges for k in pair}
    stock.update({k: 1 for k in m.pump.r.MATCHED[2]})
    stock.update({m.pump.BASE + i: 1 for i in (1360, 1361, 1362)})
    stock.update({m.pump.r.A: 6, m.pump.r.B: 0, m.pump.BASE + 1363: 5})
    start = stock.copy()
    words = json.loads((m.pump.HERE / "readings.json").read_text())["circuits"][:2]
    for row in study["launches"]:
        for sign in (1, -1):
            e = [Q() for _ in edges]
            f = [Q() for _ in p["ids"]]
            count = 0
            for j, n in enumerate(row["turns"]):
                if j:
                    e, f = m.pump.step(p, e, f)
                for s, turn in zip((sign * n, -sign * n), words, strict=True):
                    for _ in range(abs(s)):
                        for a, b in turn["positive_exchanges"][:: 1 if s > 0 else -1]:
                            count += 1
                            x, y = stock[a], stock[b]
                            stock[a], stock[b] = y, x
                            charge = (
                                m.pump.r.CHARGE_THIRDS[y] - m.pump.r.CHARGE_THIRDS[x]
                            )
                            if (a, b) not in edges:
                                a, b, charge = b, a, -charge
                            e[edges.index((a, b))] += charge
                        assert stock == start
            assert count == row["swaps"]
            for x, y, _ in m.signals(row["turns"]):
                assert e == [sign * x * int(v) for v in C[:, 0] - C[:, 1]]
                assert f == [sign * y, -sign * y] + [0] * (len(f) - 2)
                e, f = m.pump.step(p, e, f)
    word = [1]
    for j in range(15):
        for odd in (0, 1):
            w = np.convolve(word, [1, -1] if odd else [1]).tolist()
            assert m.energy_proof(w) == Q(1 + odd, 3 ** (2 * j + 1 + odd))
        word = np.convolve(word, [1, -1, 1]).tolist()
    x, y = Q(), Q()
    for n in (3, -4, 3):
        x, y = m.advance(x, y)
        x += n
    assert (x, y) == (0, 0)


def oscillator(b, t, rows):
    nu = sqrt(b * t) / 6
    r = (nu - 1) / (nu + 1)
    assert 0.00047 < r < 0.007
    # Number-basis calculation from the Bargmann generating function.
    N = 18
    blank = (1 - r) * r ** np.arange(N)
    out = np.zeros((N, N), complex)
    eta = 0.0
    for x, y, w in rows:
        d = sqrt(nu) * (float(x) / sqrt(b) + 1j * float(y - x) / (6 * sqrt(t)))
        eta += float(w) * abs(d) ** 2
        M = np.zeros_like(out)
        M[0, 0] = (1 - r) * exp(-(1 - r) * abs(d) ** 2)
        for j in range(1, N):
            M[0, j] = M[0, j - 1] * (1 - r) * d.conjugate() / sqrt(j)
        for i in range(1, N):
            M[i] = (1 - r) * d * M[i - 1] / sqrt(i)
            M[i, 1:] += r * np.sqrt(np.arange(1, N) / i) * M[i - 1, :-1]
        M[::2, 1::2] = M[1::2, ::2] = 0
        out += float(w) * M
    assert np.max(abs(out - out.conj().T)) < 1e-15
    assert abs(out.trace() - 1) < 1e-14
    return r, blank, out, -log(r) * eta


def test_slopes_full_and_clipped():
    witness = False
    for row in m.run()["two_bit"]:
        for age in (0, 1, 7):
            for b, t in [(16.50, 2.186), (16.77, 2.205), (16.72, 2.19)]:
                r, p, q, D = oscillator(b, t, m.signals(m.WORDS[row["waits"]], age))
                change = q - np.diag(p)
                cost = (abs(change) ** 2 / np.sqrt(np.outer(p, p))).sum()
                for s in (0, float(Q(row["duty"]))):
                    lam, V = np.linalg.eigh(np.diag(p) + s * change)
                    delta = np.diag(V.conj().T @ change @ V).real
                    g = -delta @ np.log(lam)
                    assert -1e-9 < 1 - g / D < row["oscillator_ppm"] * 1e-6
                    assert (
                        D - g
                        <= s
                        * cost
                        / max(1 - s, 1 - float(Q(row["max_added_occupation"])) / r)
                        + 1e-14
                    )
                    for top in (1, 3):

                        def clip(a):
                            return np.r_[a[:top], a[top:].sum()]

                        dp = clip(change.diagonal().real)
                        h = -dp @ np.log(clip(p) + s * dp)
                        if top == 3:
                            assert -1e-9 < 1 - h / D < row["total_ppm"] * 1e-6
                        elif s == 0 and 1 - h / D > 0.01:
                            witness = True
    assert witness
