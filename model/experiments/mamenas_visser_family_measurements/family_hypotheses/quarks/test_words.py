import json
from hashlib import sha256

import numpy as np

from . import __main__ as m


def truth(U, quartet):
    a, b = m.amps(U, quartet)
    return (a * b.conjugate()).imag


def test_direct_two_copy_detector_and_phase_conventions():
    rng = np.random.default_rng(74163)
    random = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    U, _ = np.linalg.qr(random)
    for quartet in m.QUARTETS:
        (i, k), (j, last_in) = quartet
        # Two particles in distinct copy rails and a coherent order pointer.
        joint = np.zeros((2, 3, 3), complex)
        joint[0, j, last_in] = joint[1, last_in, j] = 1 / np.sqrt(2)
        evolved = np.einsum("aj,bk,cjk->cab", U, U, joint)
        post = evolved[:, i, k]
        a, b = m.amps(U, quartet)
        np.testing.assert_allclose(post, [a / np.sqrt(2), b / np.sqrt(2)], atol=1e-15)
        plus = np.array([1.0, -1j]) / np.sqrt(2)
        minus = np.array([1.0, 1j]) / np.sqrt(2)
        np.testing.assert_allclose(
            abs(np.vdot(plus, post)) ** 2 - abs(np.vdot(minus, post)) ** 2,
            truth(U, quartet),
        )
        _, ph = m.phase_set(rng)
        np.testing.assert_allclose(truth(ph[0] @ U @ ph[1], quartet), truth(U, quartet))
    np.testing.assert_allclose(truth(U, m.QUARTETS[0]), -truth(U, m.QUARTETS[1]))
    np.testing.assert_allclose(truth(m.FOURIER, m.QUARTETS[0]), 1 / (6 * np.sqrt(3)))


def test_full_native_branch_canonical_completion_conjugacy_and_held_records():
    d = json.loads((m.HERE / "results.json").read_text())
    assert (
        d["protocol_sha256"]
        == sha256((m.HERE / "PROTOCOL.md").read_bytes()).hexdigest()
    )
    assert len(d["words"]) == 48 and len([s for s in d["words"] if s["cell"]]) == 36
    tab = {(w["cell"], w["port"]): w for w in d["words"]}
    for cell, port, b, edges in m.routes(d["source_rows_hex"]):
        row = tab[cell, port]
        sl = slice(3 * b, 3 * b + 3)
        full = np.eye(6)
        for edge in edges:
            full = m.law.seam_kraus(edge, np.sqrt(2))[b] @ full
        N = m.transport(edges, b, "registered")
        U = m.transport(edges, b, "quadrupole")
        np.testing.assert_allclose(full[sl, sl], N, atol=1e-14)
        np.testing.assert_allclose(N.imag, 0, atol=1e-14)
        np.testing.assert_allclose(
            m.transport(edges, b, "conjugate current"), U.conj(), atol=1e-14
        )
        if b == 1:
            np.testing.assert_allclose(U, N, atol=1e-14)
        for k, lab in enumerate(row["labs"]):
            ph = [
                np.diag(np.exp(1j * np.array(ps)))
                for ps in lab["endpoint_phase_angles"]
            ]
            us = (
                N,
                U,
                U.conj(),
                m.transport(edges[::-1], b, "registered"),
                m.transport(edges[::-1], b, "quadrupole"),
                ph[0] @ U @ ph[1],
                m.FOURIER @ N,
            )
            for arm, unit in zip(m.ARMS, us, strict=True):
                counts = lab["arms"][arm]
                for v, quartet in zip(
                    ("primary", "other_colours"), m.QUARTETS, strict=True
                ):
                    bank = counts[v]
                    xy = np.array(bank["pointer_plus_minus_refused_XY"])
                    assert np.all(xy.sum(axis=1) == m.SHOTS)
                    x, y = (xy[:, 0] - xy[:, 1]) / m.SHOTS
                    val = (complex(x, y) * (1, -1j)[k]).imag
                    assert val == bank["imaginary"]
                    lo, hi = bank["imaginary_interval"]
                    assert lo <= truth(unit, quartet) <= hi
    assert m.summary(d["words"]) == d["summary"]
    assert d["summary"]["held/registered/0"]["same_resolved_sign"] == 0
    assert d["summary"]["held/quadrupole/0"]["same_resolved_sign"] == 12
    assert d["summary"]["held/quadrupole/1"]["same_resolved_sign"] == 0
