"""Complete colour-input check of the terminal effects, with no intermediate readouts."""

from itertools import combinations_with_replacement, product
import json

import numpy as np
from scipy.linalg import expm
from flint import ctx

from . import outside_words as w


def operators():
    i = np.eye(27)
    swaps = [
        i.reshape((3,) * 6).swapaxes(a, b).reshape(27, 27)
        for a, b in ((1, 2), (0, 1), (0, 2))
    ]
    c = swaps[0] @ swaps[1]
    return np.array([i, *swaps, (c + c.T) / 2, (c - c.T) / (2j)])


def direct_readings():
    homes, edges, _ = w.rc.registration()
    all_words = list(product((1, 2, 3), repeat=3))
    measures = np.zeros((22, 4, 27, 27), complex)
    weight, lap, s, readers, _, h = w.light.chart()
    for stock in combinations_with_replacement((1, 2, 3), 3):
        sec = w.rc.Sector(edges, dict(zip(homes, (*stock, 0), strict=True)), (0, 0, 0))
        ordered = [tuple(x[sec.owners.index(i)] for i in homes) for x in sec.words]
        vac = np.array([word.index(0) for word in ordered])
        assert all(
            tuple(-int(v <= k) for k in range(3)) == f
            for v, f in zip(vac, sec.fluxes, strict=True)
        )
        start = np.flatnonzero(vac == 3)
        cols = [all_words.index(ordered[i][:3]) for i in start]
        u = np.eye(len(vac))[:, start]
        visits = [expm(-1j * sec._generator(edge)) for edge in sec.layers]
        for j in range(1, 22):
            u = visits[(j - 1) % 3] @ u
            for k in range(4):
                obs = u[vac == k]
                measures[j, k][np.ix_(cols, cols)] = obs.conj().T @ obs
    # Direct stopped propagation after the material question.
    for v in range(4):
        drive = -int(v == 0) * s - int(v <= 1) * s - int(v <= 2) * h
        rates = []
        for sign in (-1, 0, 1):
            flux = sign * s
            q = 0 * s
            for _ in range(3):
                flux -= (drive + lap * q) / 3
                q += weight * flux
                if _ == 0:
                    assert 9 * (readers["P0"].T * q)[0] == 3 - v + 3 * sign
            rates.append(q)
        assert rates[2] + rates[0] == 2 * rates[1]
    return measures


def test_every_input_and_held_prediction():
    data = json.loads(w.OUT.read_text())
    assert w.report() == data
    measures = direct_readings()
    ops = operators()
    unit, x, y, z, _, j = ops
    u = (unit + 1j * y) @ (unit + 1j * x) / (1 + 1j) ** 2
    np.testing.assert_allclose(
        u @ z @ u.conj().T, (3 * z - x + 2 * y - 2 * j) / 4, atol=1e-14
    )
    with ctx.workprec(160):
        vacancy, _ = w.instruments()
        for j, row in zip(data["marks"], vacancy, strict=True):
            observed = np.einsum("i,ijk->jk", np.array(list(map(float, row))), ops)
            assert np.max(abs(observed - measures[j, 3])) < 1e-12
    a = np.log(2) / 3 + np.log(3) / 10
    k = 3 * np.log(3) / 10
    target = np.array([a / 2] * 3 + [-k / 2, 0]) @ ops[1:].reshape(5, -1)
    goal = target.reshape(27, 27)
    held = measures[21, 3]
    terminal = measures[list(w.TIMES), 3]
    remote = np.array(
        [measures[j, 3 - b] for j, b in data["receiver"]["trial_stops_and_bins"]]
    )

    def center(m):
        return m - np.trace(m) * ops[0] / 27

    for table, key in [
        (terminal, data["all_triples"]),
        (remote, data["receiver"]["forecast"]),
    ]:
        for desired, name in [(goal, "dZ_per_rate"), (held, "rate_21_change_per_rate")]:
            reconstructed = np.einsum("i,ijk->jk", key[name], table)
            assert np.max(abs(center(desired - reconstructed))) < 1e-11


def test_steady_control():
    n = w.n
    n.preparation()  # strict bound on the allowed displacement
    info = json.loads(w.OUT.read_text())
    observations = info["invisible_at_GH"]
    coeff = np.array(observations["cosine1_sine123"])
    assert abs(coeff.sum() - 1) < 3e-12
    # Independent complex products in the original singlet basis
    with ctx.workprec(128):
        matrix = np.array(w.frame().tolist(), float)
    x, y = n.sweep()
    unit = np.eye(42)
    f = (x + 1j * y) / 16
    cycle = n.swap("GH") @ n.swap("GI")
    for i, power in enumerate((1, 1, 2, 3)):
        r = np.linalg.matrix_power(f, power)
        b = np.linalg.inv(r)
        op = (r + b) / 2 if i == 0 else (r - b) / (2j)
        drive = (op - unit * np.trace(op) / 42) / 42
        c = np.trace(drive @ cycle)
        vec = [np.trace(drive @ n.swap(s)).real for s in ("GH", "GI", "HI")] + [
            c.real,
            c.imag,
        ]
        np.testing.assert_allclose(matrix[:, i], vec, atol=1e-13)
    v = np.array(observations["difference_at_V_plus_minus_one_sixteenth"])
    assert v[0] == 0 and v[1] > 5e-5 and v[4] < -2e-4
    key = info["steady_four"]
    assert abs(8 * v[:4] @ key["dZ_per_rate"] - observations["dZ"]) < 3e-10
    assert abs(v[:4] @ key["rate_21_change_per_rate"] - v[-1]) < 2e-11
