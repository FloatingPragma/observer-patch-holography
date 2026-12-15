"""Different replay using terminal shots and exact linear independence on word columns."""

import json
import numpy as np
import sympy as sp

from . import visible_modes as a


def test_full_support():
    data = json.loads(a.OUT.read_bytes())
    gram = sp.Matrix(data["support_gram"])
    assert gram.det() % 101 == data["determinant_mod_101"] != 0
    w, flags, rows = a.prepare()
    assert not np.any((flags * w).sum(0))
    r = flags[:8] * w
    early = a.play(flags[:8] * a.play(w, rows), rows, -1)
    late = a.play(flags[:8] * a.play(w, rows, -1), rows)
    m = np.concatenate([r, 256 * (early + late)]).reshape(16, -1)
    np.testing.assert_array_equal(
        (m @ m.conj().T).real, np.array(gram.tolist(), dtype=np.int64)
    )


def test_saved_and_positive_control():
    record = a.report()
    saved = json.loads(a.OUT.read_bytes())
    for k, v in record.items():
        if k in (
            "support_gram",
            "order",
            "release",
            "holders",
            "manifest_sha256",
            "determinant_mod_101",
        ):
            assert v == saved[k]
        else:
            np.testing.assert_allclose(v, saved[k], atol=2e-10, rtol=0)
    # Coherent cosine propagation on a whole three-mode interval, and the same
    # propagation with one position absent from the receiver list.
    A = np.array([[0.1, 0.2, 0], [0.2, 0.3, 0.2], [0, 0.2, 0.1]])
    assert np.max(abs(np.linalg.eigvalsh(A))) < 1
    B = 2 * A @ A - np.eye(3)
    for count, rank in [(3, 0), (2, 1)]:
        c = A[:count, :count]
        r = B[:count, :count] - 2 * c @ c + np.eye(count)
        assert np.linalg.matrix_rank(r, tol=1e-12) == rank


def test_conditional_replay_and_error_margin():
    from .test_nested_screen import purify

    record = json.loads(a.OUT.read_bytes())
    _, flags, rows = a.prepare()
    raw = 1 - 9 * np.array(record["reference_mismatch"]) / 4
    slope = -9 * np.array(record["mismatch_derivatives_Y1_Y3"]) / 4
    for t in (-1 / 8, 1 / 8):
        psi, _ = purify(t)
        for sender, receiver in [(0, 8), (1, 2), (3, 3), (6, 7), (7, 7)]:
            first = (flags[sender] + 1) / 3
            end = (flags[receiver] + 1) / 3
            yes, no = psi * first, psi * (1 - first)
            for k in range(3):
                m = np.linalg.norm(yes * (1 - end)) ** 2 + np.linalg.norm(no * end) ** 2
                assert (
                    abs(
                        1
                        - 9 * m / 4
                        - raw[k, sender, receiver]
                        - t * slope[k, 0, sender, receiver]
                    )
                    < 2e-10
                )
                if k < 2:
                    yes, no = a.play(yes, rows), a.play(no, rows)
    G = raw[0, :8, :8]
    C, D = [(x + x.T) / 2 for x in raw[1:, :8, :8]]
    block = np.block([[G, C], [C, (G + D) / 2]])
    assert np.linalg.eigvalsh(block)[0] > 0.013
    assert np.max(abs(raw.sum(axis=-1))) < 2e-9
