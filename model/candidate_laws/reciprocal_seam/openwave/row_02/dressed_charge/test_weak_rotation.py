"""Verify the address, chart multiplication and both charge currents independently."""

from itertools import combinations

import numpy as np
from sympy import Poly, Symbol

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_rotation as r


def close(a, b):
    np.testing.assert_allclose(a, b, atol=1e-11, rtol=0)


def test_fifth_root_interpolation_and_exact_clean_amplification():
    z = Symbol("z")
    mod = Poly(1+z+z**2+z**3+z**4, z)
    d = 1+2*z+2*z**4
    a = (d-1)/4
    assert Poly(d**2-5, z).rem(mod).is_zero
    assert Poly(5*a-20*a**3+16*a**5-1, z).rem(mod).is_zero
    for fast in (False, True):
        # The four target phase exponents and the polynomial of one bare turn.
        target = [z**4, z**4, z, z] if fast else [-z**2, -z**3, -z**2, -z**3]
        coeff = [10-2*d, 0, 2*d, 5-d, 5+d] if fast else [8, 2*d-2, 3-d, 3+d, 8-2*d]
        for reverse in (False, True):
            raw = [(8-c if reverse else c) for c in coeff]
            numeric = [complex(Poly(c, z).eval(np.exp(2j*np.pi/5)))/20 for c in raw]
            close(r.weights(fast, reverse), numeric)
            assert min(r.weights(fast, reverse)) >= 0 and sum(raw) == 20
            for k, phase in enumerate(target, 1):
                value = sum(c*z**(k*j) for j, c in enumerate(raw))
                assert Poly(value-(-1)**reverse*20*a*phase, z).rem(mod).is_zero


def currents(q):
    """Apply the two orders of charge phase and swap before contracting."""
    masks = np.array([np.isin(r.inv.WORDS[:, 3:], i).any(axis=1) for i in range(12)])
    raw = []
    for i, j in r.cur.EDGES:
        swap = r.inv.exchange(i, j)
        phase = 1-2*masks[i, :, None]
        raw.append(q.T@(swap@(phase*q)-phase*(swap@q)))
    return 1j*np.array(r.cur.frames())@np.array(raw).reshape(30, -1)/(2*np.sqrt(240))


def test_two_currents_and_address_reset_on_every_input():
    for line, constants in (("low", [[.05277205], [-.01351498]]),
                            ("high", [[.00680291, .00136420], [.00247235, .00729152]])):
        q, bare = r.chamber(line)
        d = len(q[0])
        charges = currents(q).reshape(2, 12, d, d)
        slow, fast = r.turns(line), r.turns(line, "fast")
        close(r.turns(line, "reversed"), -slow)
        close(slow@fast, -bare)
        for k, table in enumerate((slow, fast)):
            for x, (v, p) in enumerate(zip(table, r.chart()[0], strict=True)):
                close(v.T@v, np.eye(d))
                close(v@charges[k]@v.T, charges[k, p])
                close(v@charges[1-k]@v.T, charges[1-k])
                sign = (v.T-v)/(2j*np.sin((k+1)*np.pi/5))
                np.testing.assert_allclose(charges[k, x]@sign, np.diag(np.repeat(constants[k], 4)),
                                           atol=1e-8, rtol=0)
                close(np.linalg.matrix_power(v, 5), (-1)**(1-k)*np.eye(d))
                for u, t in zip(bare, r.chart()[0], strict=True):
                    close(u@v@u.T, table[t[x]])
        close(r.turns(line, "parked"), np.broadcast_to(np.eye(d), bare.shape))


def test_all_multiplication_signs_and_every_commuting_half_turn_pair():
    paths = r.chart()[1]
    halves = [np.array(p) for p in paths if r.cur.ob.character(np.array(p)) == 0]
    pairs = [(p, q) for p, q in combinations(halves, 2) if np.array_equal(p[q], q[p])]
    assert len(pairs) == 15
    for line in r.REFERENCE:
        for mode in ("plain", "slow", "fast", "reversed"):
            table = r.turns(line, mode)
            lift = {p: r.product(table, path) for p, path in paths.items()}
            for p, v in lift.items():
                for x, t in enumerate(r.chart()[0]):
                    z = lift[tuple(t[list(p)])]
                    result = table[x]@v
                    close(result, z if mode == "plain" or np.vdot(z, result) > 0 else -z)
            for p, q in pairs:
                a, b = lift[tuple(p)], lift[tuple(q)]
                close(a@b, b@a if mode == "plain" else -b@a)
                close(a@a, np.eye(len(a))*(1 if mode == "plain" else -1))


def test_random_physical_chart_and_same_input_span():
    for line, expected in zip(r.REFERENCE, (.5, .376357318126), strict=True):
        m = r.delivery(line)
        q = np.linalg.qr(m)[0]
        projector = q@q.conj().T
        physical = r.turns(line, "plain")
        u = np.array([r.product(physical, path) for path in r.chart()[1].values()])
        averaged = (u.transpose(0, 2, 1)@projector@u).mean(axis=0)
        copies = len(projector)//4
        partial = np.einsum("abcb->ac", projector.reshape(copies, 4, copies, 4))
        close(averaged, np.kron(partial, np.eye(4)/4))
        close(np.vdot(m, averaged@m)/np.vdot(m, m), expected)
        close(r.pointers(line, "fixed"), 0)
        v = r.turns(line)[:2]
        close(r.pointers(line), (v.transpose(0, 2, 1)@v.transpose(0, 2, 1)-v@v)/(2j))


def test_rotated_source_against_real_blank_and_marked_rail():
    data = r.run()
    assert data["order_bright"] == {m: [int(m in ("plain", "parked"))]*2
                                      for m in ("slow", "fast", "plain", "reversed", "parked")}
    for line in r.REFERENCE:
        # Without the plate the R to slow-only map has just one nonscalar input.
        m = r.delivery(line, plate=False)
        close(m, r.inv.instrument(phase=line == "low")[0])
        for v in r.turns(line):
            signal = m.T@(v.T-v)@m
            close(signal, -signal.T)
            close(np.diag(signal), 0)
        close(r.probabilities(line), r.probabilities(line, "reversed"))
        assert data["slow"][line]["score"][0] > 2.08
        for mode in ("copied", "fast", "plain", "parked", "fixed"):
            assert max(map(abs, data[mode][line]["score"])) < 2
    for mode in ("slow", "fast", "plain", "reversed", "parked", "copied", "fixed"):
        bank = data[mode]
        total = bank["blocked"]+bank["refused"]
        for line in r.REFERENCE:
            n = bank[line]["paid"]
            assert n == np.sum(bank[line]["counts"])
            total += n
        assert total == r.rail.TRIALS
