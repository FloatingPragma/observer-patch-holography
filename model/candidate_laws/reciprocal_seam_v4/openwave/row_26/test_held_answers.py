"""Exact norm certificate, deferred classical read and two-answer tomography."""

import json
from math import log

import numpy as np
import sympy as sp

from . import held_answers as h


def same(x, y, atol=4e-13):
    np.testing.assert_allclose(x, y, rtol=0, atol=atol)


def test_norm_certificate():
    # Use full turns and discarded wires independently of the readout code.
    kron = sp.kronecker_product
    ident = sp.eye(3)
    swap = sp.Matrix(h.j.colour.SWAP.astype(int))
    turn = (sp.eye(9) + sp.I * swap) / (1 + sp.I)
    mixed = ident / 3
    x = sp.diag(1, 0, 0)

    def before(y, p):
        gh = ((1 + p) * sp.eye(9) + (1 - 3 * p) * swap) / 12
        t = kron(ident, turn) * kron(turn, ident)
        word = (t * kron(x, gh) * t.H).expand()
        pair = sum((word[i : i + 9, i : i + 9] for i in (0, 9, 18)), sp.zeros(9))
        pair = swap * pair * swap
        # Memory, G, new colour. Trace the last colour after its turn.
        u = kron(ident, turn)
        for new in (mixed, y):
            word = (u * kron(pair, new) * u.H).expand()
            pair = sum((word[i::3, i::3] for i in range(3)), sp.zeros(9))
        return pair

    for y in (x, sp.diag(0, 1, 0), sp.ones(3) / 3):
        omega = kron((ident + x) / 4, (mixed + y) / 2)
        lo, hi = [before(y, p) for p in (sp.Rational(1, 6), sp.Rational(1, 2))]
        tau, drive = (hi + lo) / 2, 6 * (hi - lo)
        same(
            np.array(tau, complex),
            h.carried(np.array(x, complex), np.array(y, complex), 1 / 3),
        )
        for end in (omega, tau):
            inv = end.inv()
            for a, limit in ((drive, 2), (tau - omega, sp.Rational(1, 18))):
                score = (a * inv * a).trace().expand()
                assert score.is_Rational and 0 <= score <= limit


def test_local_names_and_reset():
    # The first name is read immediately. The independent return requires
    # no retention of phase for the repeated-name statistic.
    phase = np.diag([1, 1j, -1])
    for basis in (*h.j.bases(), h.j.UNIT @ phase, list(h.j.bases())[1] @ phase):
        rotated = [h.j.ray(v) for v in basis]
        for sigma in (h.MIX, h.RAYS[0], h.RAYS[5]):
            for p in (1 / 6, 1 / 3, 1 / 2):
                memory = np.mean(
                    [
                        h.output(h.carried(x, y, p), sigma)
                        for x in h.RAYS[:3]
                        for y in h.RAYS[:3]
                    ],
                    axis=0,
                )
                posterior = 0
                for i, projector in enumerate(rotated):
                    # Launch trits are averaged, so G's conditional colour
                    # rotates with the first projection.
                    g = h.j.first(p)[:, i].mean(axis=0)
                    dest = h.j.reader(basis.T @ g @ basis.conj(), sigma, h.MIX)
                    posterior += np.trace(projector @ dest).real
                odd = np.trace(memory @ h.j.colour.ODD)
                same(odd, 1 - 2 * posterior)
                same((p + 1 / 3) / 2, 17 / 3 - 16 * posterior)
                same(odd, (1 / 3 + (p - 1 / 3) / 16))


def test_full_readout_and_receipt():
    data = json.loads(h.OUT.read_bytes())
    replay = h.report()
    for key in ("manifest_sha256", "stations", "scope"):
        assert replay[key] == data[key]
    same(replay["certified_floor"], data["certified_floor"])
    assert replay["certified_floor"] > 0.01324
    for key in ("uniform", "fixed_zero"):
        for name, value in replay[key].items():
            same(data[key][name], value)
        assert replay[key]["minimum_blank_eigenvalue"] >= 1 / 72
        assert replay[key]["total_residual"] > replay["certified_floor"]
    # Within each stored copy the two settings are chosen independently.
    # Four complete bases on each qutrit reconstruct the entire memory.
    effects = np.array([np.kron(x, y) for x in h.RAYS for y in h.RAYS])
    labels = np.array(
        [np.kron(x - h.MIX * 3 / 4, y - h.MIX * 3 / 4) for x in h.RAYS for y in h.RAYS]
    )
    x, y, sigma = h.RAYS[4], h.RAYS[9], h.RAYS[10]

    def read(s):
        state = h.output(h.carried(x, y, 2 * s - 1 / 3), sigma)
        counts = np.einsum("ijk,kj->i", effects, state).real
        recover = np.einsum("i,ijk->jk", counts, labels)
        same(state, recover)
        assert np.linalg.eigvalsh(recover)[0] >= 1 / 144
        return recover

    lo, ref, hi = read(1 / 4), read(1 / 3), read(5 / 12)

    def entropy(s):
        vals = np.linalg.eigvalsh(read(s))
        return -vals @ np.log(vals)

    step = 1e-5
    same(
        (entropy(1 / 3 + step) - entropy(1 / 3 - step)) / (2 * step),
        h.slope(ref, 6 * (hi - lo)),
        atol=1e-9,
    )

    # Replacing both G and H by another copy of the same source removes
    # correlations and restores cancellation.
    def reset(p):
        def one(a):
            return h.carried(a, y, p).reshape((3,) * 4).trace(axis1=1, axis2=3)

        return np.kron(one(x), one(y))

    same(
        log(2)
        + h.slope(reset(1 / 3), (reset(1 / 3 + step) - reset(1 / 3 - step)) / step),
        0,
        atol=1e-9,
    )
