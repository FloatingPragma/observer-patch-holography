"""Exact charge algebra and a separate two-pulse detector construction."""

from itertools import product

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from model.candidate_laws.reciprocal_seam.openwave.row_02.charge_echo import measure as echo
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_algebra as a

ports = a.pol.c.ports
w = ports.w
AT = np.array([[(j in word[1:]) for word in w.WORDS] for j in a.PORTS])
IDENTITY = sp.eye(4)
SQUARE = sp.Rational(81, 6050)


def columns():
    h, c, z = (x.astype(np.int64) for x in w.chamber())
    return tuple(z@part[:, [0, 1, 3, 4]] for part in (10*c, 10*c-h@c))


def test_words_of_length_three_span_all_matrices():
    x, y = columns()
    assert 162**2 % 1009 == 10
    b = (x+162*y) % 1009
    gram = sp.Matrix(b.T@b % 1009)
    assert gram.det() % 1009 == 323
    inv = np.asarray(gram.inv_mod(1009), dtype=np.int64)
    ops = [inv@(b[at].T@b[at] % 1009) % 1009 for at in AT]
    words = [p for k in range(4) for p in product(range(3), repeat=k)]
    rows = []
    for i in [0, 1, 2, 3, 5, 6, 7, 9, 10, 11, 16, 18, 19, 20, 24, 28]:
        m = np.eye(4, dtype=np.int64)
        for j in words[i]:
            m = m@ops[j] % 1009
        rows.append(m.ravel().tolist())
    assert DomainMatrix.from_list_sympy(16, 16, rows).convert_to(sp.GF(1009)).det() == 608


def simplify(m):
    return sp.expand(m).applyfunc(sp.radsimp)


def exact():
    x, y = columns()

    def gram(u, v):
        return sp.Matrix(x.T@u+10*y.T@v)+sp.sqrt(10)*sp.Matrix(x.T@v+y.T@u)

    inv = simplify(gram(x, y).inv())
    ops = [simplify(inv@gram(x*at[:, None], y*at[:, None])) for at in AT]
    r, = [g for g in ports.fix((2, 8)) if np.any(g != np.arange(12))]
    idx = [w.WORDS.index(ports.move(v, r)) for v in w.WORDS]
    return ops, simplify(inv@gram(x[idx], y[idx]))


def test_exact_gap_and_parity_switch():
    ops, mirror = exact()
    q = sp.zeros(16)
    for m in ops:
        k = m-IDENTITY/6
        assert k.trace().expand() == 0 and sp.expand(k@k) == SQUARE*IDENTITY
        q += sp.kronecker_product(k, k.T)/SQUARE
    mat = DomainMatrix.from_Matrix(simplify(q), extension=True)
    t = sp.Symbol("t")
    cubic = 25*t**3-45*t**2-105*t+157
    polynomial = ((t-3)*(t+1)**2*(5*t-7)*(5*t**2+10*t-11)
                  *(5*t**2+10*t+1)**2*cubic**2/390625)
    assert [mat.domain.to_sympy(c) for c in mat.charpoly()] == sp.Poly(polynomial, t).all_coeffs()
    assert min(sp.Poly(cubic.subs(t, t+sp.Rational(5, 2)), t).all_coeffs()) > 0
    assert mirror.trace() == 0 and sp.expand(mirror@mirror) == IDENTITY
    for m in ops[1:]:
        assert sp.expand(m@mirror-mirror@m) == sp.zeros(4)
    for sign in (-1, 1):
        p = (IDENTITY+sign*mirror)/2
        k = simplify(p@ops[0]@(IDENTITY-p)@ops[0]@p/SQUARE)
        assert k.charpoly().all_coeffs() == [1, -sp.Rational(6, 5), sp.Rational(1, 5), 0, 0]


def test_reciprocal_meter_and_uncharged_pointer_agree():
    basis, _ = a.pol.frame()
    _, meters = a.instruments(basis)
    calibration = a.calibration()
    assert [row["initial"] for row in calibration.values()] == ["0", "-93/28", "-75/28"]
    assert [row["peer"] for row in calibration.values()] == [
        (1553752647, 3), (1553752968, 1), (1553752688, 10)]
    for j in a.PORTS:
        for stock, changes in calibration[j]["changes"].items():
            flag = int(echo.shift(stock)[5, 0])
            assert changes == [3*flag, -3*flag]
        direct = basis.T@((np.array(w.WORDS)[:, 1:] == j).any(axis=1)[:, None]*basis)
        np.testing.assert_allclose(meters[j], direct, atol=1e-14)


def test_two_pulses_on_the_full_word_space():
    # Keep both orientations of each occupied site against a vacant peer.
    # A vacancy facing a vacancy occupies just the first row.
    basis, spin = a.pol.frame()
    signs, meters = a.instruments(basis)
    rng = np.random.default_rng(42)
    received = (rng.normal(size=(4, 4))+1j*rng.normal(size=(4, 4)))@a.pol.launch(spin)
    received /= np.linalg.norm(received)
    for j, at in zip(a.PORTS, AT, strict=True):
        occupied = (np.array(w.WORDS) == j).any(axis=1)

        def pulse(v, t):
            z = (1-np.exp(-1j*t))/2
            y = v.copy()
            y[:, occupied] += z*(v[::-1, occupied]-v[:, occupied])
            return y

        for gain in (1, .5):
            probs = a.probabilities(received, signs, meters[j], gain)
            for k, p in enumerate(signs):
                state = np.zeros((2, 660, 2), dtype=complex)
                state[0] = basis@p@received
                out = pulse(state, gain*np.pi)
                np.testing.assert_allclose(pulse(out, 3*gain*np.pi), state, atol=1e-14)
                for flag in (0, 1):
                    selected = out.copy()
                    selected[1, at != bool(flag)] = 0
                    if flag:
                        selected[0] = 0
                    back, leaked = pulse(selected, 3*gain*np.pi)
                    line = basis.T@back
                    np.testing.assert_allclose(probs[k, flag], [
                        np.linalg.norm(p@line)**2, np.linalg.norm(signs[1-k]@line)**2,
                        np.linalg.norm(back-basis@line)**2, np.linalg.norm(leaked)**2],
                        atol=1e-14)


def test_counts_with_a_known_uniform_real_part():
    # The attenuation is a detector control, independent of the costly passage.
    result = a.observe(1e-5*a.I)
    for row in result["rows"]:
        assert row["missed"]+row["arrivals"] == a.TRIALS
        counts = np.asarray(row["counts"])
        assert counts.sum() == row["arrivals"] and counts[:, :, 1].sum() == row["flip"]
        if row["port"]:
            assert row["flip"] == 0
        else:
            assert abs(row["prediction"]-float(6*SQUARE/5)*row["gain"]**2) < 1e-13
            assert row["interval"][0] < row["prediction"] < row["interval"][1]
