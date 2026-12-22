"""Two-rail material interferometer and a sector-changing optical calibration control."""

from itertools import product
from math import sqrt

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_03.clock_handoff.instrument import (
    compare,
    embed,
)
from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.instrument import (
    MESH,
    loaded_source,
    mass,
    rest,
    source,
)

SIGN = (1, -1)
WAIT = (0, 16, 32, 64)
BIAS = 3 / 8
OSC = 1 / 2
HISTORIES = {
    "canonical": (0.0, 0.0, 0.0),
    "left": (BIAS, 0.0, 0.0),
    "right": (0.0, BIAS, 0.0),
    "uniform": (BIAS, BIAS, 0.0),
    "left_rephased_pointer": (BIAS, 0.0, BIAS),
}
SWAP = np.eye(36).reshape(6, 6, 36).transpose(1, 0, 2).reshape(36, 36)


def extract():
    ex, optical, _, _ = loaded_source()
    tape = rest.sphere.steps(ex)
    labels = rest.sphere.first_word(ex)
    assert len(tape) == 84
    result = {}
    for p in mass.PORTS:
        b = min(
            q
            for q in range(12)
            if labels[q] == 0 and tuple(sorted((p, q))) in law.LABELLING
        )
        assert labels[p] == 1
        u1, occupied, _, _, _ = source(ex, p, optical["contrast"])
        _, blank, _, _, _ = source(ex, b, optical["contrast"])
        u0, _ = rest.material(tape, p, 0, optical["contrast"])
        offers = sum(p in (i, j) for i, j, _, _ in tape)
        result[p] = (b, offers, u1.real, u0.real, occupied.real, blank.real)
        for arr in (occupied, blank, u1, u0):
            assert np.max(abs(arr.imag)) < 1e-12
    return optical["cell_excerpt_sha256"], optical["contrast"], result


def source_checks(p, b, u, h):
    e, g = embed(u, 1), embed(h, 0)
    product_ray = np.kron(e, g)
    # Same premeasurement isometry. Switching only its final basis leaves the
    # single-register unread map unchanged on the full operator algebra.
    for s in SIGN:
        k0, k1 = law.seam_kraus((p, b), 0 if s == 1 else sqrt(2))
        factors = ((k0 + k1) / sqrt(2), (k0 - k1) / sqrt(2))
        for i, j in product(range(6), repeat=2):
            x = np.outer(np.eye(6)[i], np.eye(6)[j])
            native = sum(k @ x @ k.conj().T for k in (k0, k1))
            erased = sum(k @ x @ k.conj().T for k in factors)
            np.testing.assert_allclose(native, erased, atol=1e-13, rtol=0)
        v = (product_ray + s * SWAP @ product_ray) / sqrt(2)
        turn = k0 + k1
        for a, c in product(range(2), repeat=2):
            branch = np.kron(factors[a], factors[c]) @ v
            restored = np.kron(turn.conj().T, turn.conj().T) @ branch
            expected = (
                (-1) ** a * product_ray + s * (-1) ** c * SWAP @ product_ray
            ) / (2 * sqrt(2))
            np.testing.assert_allclose(restored, expected, atol=1e-13, rtol=0)
    branches = compare((p, b), e, g, "retained")
    by_number = [sum(r[3] for r in branches if r[1] + r[2] == n) for n in range(3)]
    moved = sum(r[3] for r in branches if r[1:3] == (0, 1))
    np.testing.assert_allclose(by_number, (0, 1, 0), atol=1e-13)
    np.testing.assert_allclose(moved, 0.5, atol=1e-13)
    return by_number, moved


def outcomes(system, pointers, word, history, data):
    _, _, u1, u0, u, h = data
    dleft, dright, detector = HISTORIES[history]
    elapsed = word / MESH
    u1 = np.linalg.matrix_power(u1, word)
    u0 = np.linalg.matrix_power(u0, word)
    # Initial sign is the actual SWAP on unlike materials for the two-rail
    # arm. The single pulse has one prescribed, calibrated preparation phase.
    if system == "pair":
        a = np.kron(embed(u1 @ u, 1), embed(h, 0)).astype(complex)
        b = np.kron(embed(u0 @ h, 0), embed(u, 1)).astype(complex)
        shift = dright
        signs = SIGN
    else:
        # |occupied,0 photons> and |blank,1 photon> are two orthogonal bands.
        # The inactive configurations are unreachable; this is an isometric reduction.
        a, b = embed(u1 @ u, 1).astype(complex), embed(u0 @ h, 0).astype(complex)
        shift = OSC
        signs = (1,)
    a *= np.exp(-1j * dleft * elapsed)
    b *= np.exp(-1j * shift * elapsed)
    if pointers != "sharp":
        a *= np.exp(1j * detector * elapsed)
    rows = []
    branches = {
        "sharp": ((1, 0), (-1, 0)),
        "mixed": tuple(product(SIGN, SIGN)),
        "erased": tuple((0, flag) for flag in SIGN),
    }[pointers]
    for first, (which, parity) in product(signs, branches):
        if which:
            v = a if which == 1 else b
        else:
            v = (a + first * parity * b) / sqrt(2)
        if system == "pair":
            # Im z uses a calibrated -pi/2 plate on the occupied left sector.
            moved = v.reshape(6, 6).copy()
            moved[3:] *= -1j
            z = complex(
                np.vdot(v, SWAP @ v).real,
                np.vdot(moved.ravel(), SWAP @ moved.ravel()).real,
            )
            accepted = 1.0
        else:
            x, y = np.vdot(embed(u, 1), v), np.vdot(embed(h, 0), v)
            z, accepted = 2 * x * y.conjugate(), abs(x) ** 2 + abs(y) ** 2
        rows.append((first, which, parity, accepted, z))
    return rows


def histogram(rows, which_quad, rng, shots):
    values = []
    for first, which, parity, weight, z in rows:
        q = z.real if which_quad == "x" else z.imag
        values.extend(((weight + q) / 2, (weight - q) / 2, 1 - weight))
    prob = np.array(values) / len(rows)
    if prob.min() < -2e-12 or abs(prob.sum() - 1) > 2e-12:
        raise ValueError("incomplete instrument")
    prob = np.maximum(prob, 0)
    draws = rng.multinomial(shots, prob / prob.sum()).reshape(-1, 3)
    return [
        [a, b, c, *map(int, ns)]
        for (a, b, c, _, _), ns in zip(rows, draws, strict=True)
    ]
