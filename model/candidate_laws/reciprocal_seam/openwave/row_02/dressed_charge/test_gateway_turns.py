"""Audit the measured charge line, compiled pulses and limits of a spin reading."""
import numpy as np
from scipy.linalg import expm
from sympy import Matrix, eye

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import gateway_turns as t


def test_all_turns_on_weighed_line():
    group = t.frame_turns.group()
    p = t.frame_turns.projector()
    b = p[:, [group.origin, int(group.bearings[:, 2].argmin())]]*np.sqrt(15)
    target = b.conj().T@t.frame_turns.matrices()@b
    np.testing.assert_allclose(target[:, None]@target[None, :], target[group.prod], atol=1e-13)
    np.testing.assert_allclose(target[1], -np.eye(2), atol=1e-13)
    for gate in t.meter.GATES:
        basis, z, x = t.channels(gate)
        h, exits, _, _ = t.meter.apparatus(gate, 0, 12, 11)
        np.testing.assert_array_equal(basis[exits], 0)
        np.testing.assert_allclose(basis[:12].T@basis[:12], np.eye(2)/2, atol=1e-14)
        np.testing.assert_allclose(basis[12:].T@basis[12:], np.eye(2)/2, atol=1e-14)
        for bank, pauli in [(z, np.diag([1, -1])), (x, np.array([[0, 1], [1, 0]]))]:
            for contact, sign in zip(bank, (1, -1), strict=True):
                # Disjoint edges of the physical graph, never a bridge.
                assert np.all(h[contact < 0] < 0)
                assert np.all(contact[:12, 12:] == 0)
                assert np.all(np.sum(contact < 0, axis=1) <= 1)
                np.testing.assert_array_equal(contact@contact, contact)
                np.testing.assert_allclose(contact@basis, basis@(np.eye(2)+sign*pauli)/2,
                                           atol=1e-14)
            angle = -.71
            np.testing.assert_allclose(t.pulse(bank, angle)@basis,
                                       basis@expm(-.5j*angle*pauli), atol=1e-14)
        ops = t.compile_turns(z, x)
        np.testing.assert_allclose(ops@basis, basis@target, atol=1e-13)
        small = basis.T@ops@basis
        np.testing.assert_allclose(small[:, None]@small[None, :], small[group.prod], atol=1e-13)
        np.testing.assert_allclose(small[32]@small[86], -small[86]@small[32], atol=1e-13)


def test_too_few_rays_for_permutations_with_phases():
    rotations = t.frame_turns.group().dest[::2]
    assert len(set(map(tuple, rotations))) == 60
    orders = []
    for r in rotations:
        s = r.copy()
        for order in range(1, 6):
            if np.array_equal(s, np.arange(30)):
                orders.append(order)
                break
            s = s[r]
    assert len(orders) == 60 and set(orders) == {1, 2, 3, 5}
    for gate in t.meter.GATES:
        for f, gain in [(0, 11), (-3, 13)]:
            h, exits, _, _ = t.meter.apparatus(gate, f, 12, gain)
            equations = (Matrix(h)-144*eye(24)).col_join(eye(24)[exits, :])
            k = Matrix.hstack(*equations.nullspace())
            assert k.cols == 5
            assert len({tuple(k.row(i)) for i in range(24)}-{(0,)*5}) == 7


def test_field_correction_with_an_untouched_reference():
    for gate in t.meter.GATES:
        basis = t.channels(gate)[0]
        swap = np.eye(24)
        for a, b in t.chamber_swaps(gate, basis):
            swap[[a, b]] = swap[[b, a]]
        np.testing.assert_array_equal(swap@swap, np.eye(24))
        # Keep a reference entangled with the two logical patterns. Field
        # records can differ by chamber, with no logical address recorded.
        bell = basis.flatten()/np.sqrt(2)
        a = bell.copy()
        a[24:] = 0
        b = bell-a
        np.testing.assert_array_equal(np.kron(swap, np.eye(2))@a, b)
        joint = np.outer(a, [1, 0])+np.outer(b, [.4j, np.sqrt(.84)])
        h, _, _, _ = t.meter.apparatus(gate, 0, 12, 11)
        # Reconstruct a unit-gain internal H Hamiltonian without field or bridge.
        edges = np.triu(h[12:, 12:] < 0, k=1).astype(float)
        lap = np.diag((edges+edges.T).sum(axis=0))-edges-edges.T
        flip = np.eye(24, dtype=complex)
        flip[12:, 12:] = expm(-1j*np.pi*lap/6)
        for sign in (-1, 1):
            branch = np.kron((np.eye(24)+sign*swap)/2, np.eye(2))@joint
            if sign < 0:
                branch = np.kron(flip, np.eye(2))@branch
            np.testing.assert_allclose(branch@branch.conj().T, np.outer(bell, bell)/2, atol=1e-14)


def test_counts_and_gain_controls():
    rows = t.run()
    assert len(rows) == 5
    for row in rows.values():
        assert abs(3*row["keep"]/16-1/8) < 1e-14
        assert row["missed_turn"] > 0 and row["missed_capture"] > 0
        assert row["exchanges"] == 84 and row["max_energy_residual"] < 1e-13
        assert abs(row["outside_best_eight"]-(3-np.sqrt(5))/8) < 1e-13
        a, b, odd, diag, half = np.array(row["counts"])/t.N
        assert abs(a-(3-np.sqrt(5))/8) < t.ERROR and abs(b-.25) < t.ERROR
        assert odd == 1 and diag == 0 and .991 < half-t.ERROR < half+t.ERROR < .992
        lo, hi = row["ratio"]
        assert 2.606 < lo < (3+np.sqrt(5))/2 < hi < 2.631
        assert row["resolved"] == 16 and sum(row["bins"]) == t.N
        assert min(k/t.N for k in row["bins"] if k)-t.ERROR > .0116
