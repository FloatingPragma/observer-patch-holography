"""Independent checks of edge choices, material aliases and electric settings."""

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_01.port_phase import lifts as l

m = l.m


def test_faces_and_electric_probe():
    record = l.replay()
    assert len(record) == 8
    for key, result in record.items():
        n = 7 if key.endswith("native") else 1
        assert result["principal"] == {
            "branches": {-1: n, 0: 20 - n},
            "failures": {"0": 0, "1": 0, "1/2": n, "1/4": n, "1/7": n},
        }
        assert result["tree"] == {
            "branches": {-n: 1, 0: 19},
            "failures": {"0": 0, "1": 0, "1/2": 1, "1/4": 1, "1/7": int(n != 7)},
        }


def test_each_edge_relift():
    data = m.inputs()
    for title in ("herald", "tilt"):
        for h in ("4", "5"):
            matrix, overlap = m.recover(data[title][h]["return_law"])
            alpha = l.principal(matrix)
            for faces in m.surfaces(overlap).values():
                phi = np.angle(m.triples(matrix, faces))
                k = l.branches(alpha, faces, phi)
                for t in faces:
                    for i, j in m.boundary(t):
                        if i > j:
                            continue
                        shifted = alpha.copy()
                        shifted[i, j] += l.TURN
                        shifted[j, i] -= l.TURN
                        change = l.branches(shifted, faces, phi) - k
                        assert sorted(change) == [-1] + [0] * 18 + [1]
                        for a in l.SHARES:
                            phase = np.exp(
                                1j * float(a) * (shifted[i, j] - alpha[i, j])
                            )
                            assert (abs(phase - 1) < 1e-10) == (a.denominator == 1)


def test_ties_and_material_equivalence():
    data = m.inputs()
    _, w = m.prior.oriented_cell_frames()
    for h, expected in (("4", [(3, 8), (5, 10)]), ("5", [(0, 11), (6, 9)])):
        for title in ("herald", "tilt"):
            matrix, overlap = m.recover(data[title][h]["return_law"])
            alpha = l.principal(matrix)
            ties = []
            for faces in m.surfaces(overlap).values():
                for t in faces:
                    for i, j in m.boundary(t):
                        if i < j and alpha[i, j] == np.pi:
                            assert alpha[j, i] == -np.pi
                            # Exact opposite transverse components and common z.
                            assert w[:2, i] == -w[:2, j]
                            z = w[2, i] / sp.sqrt(w[:, i].dot(w[:, i]))
                            assert w[2, i] == w[2, j]
                            assert -1 < (1 if h == "5" else -1) * z < 0
                            ties.append((i, j))
                        else:
                            assert np.pi - abs(alpha[i, j]) > 1e-8 or i > j
            assert ties == (expected if title == "herald" else [])

    negative, gates, _ = m.prior.pulses()
    for sign in (0, 1):
        six = np.linalg.matrix_power(gates[sign::2], 6)
        m.prior.close(six, m.prior.I2 + 2 * negative)
        m.prior.close(np.linalg.det(six), -1)


def test_unrestricted_face_lift_and_sevenths():
    data = m.inputs()
    groups, _, _ = m.prior.branches(data["source"])
    _, gates, words = m.prior.pulses()
    f = np.array([3 / 7, 18 / 7])
    for title, initial in (("herald", m.prior.I2), ("tilt", gates[5])):
        for h in (4, 5):
            raw = data[title][str(h)]["return_law"]
            other = m.prior.read(groups[h], words, f, -f, initial=initial)
            assert m.prior.saved(other) == raw
            matrix, overlap = m.recover(raw)
            alpha = l.principal(matrix)
            for faces in m.surfaces(overlap).values():
                phi = np.angle(m.triples(matrix, faces))
                b = l.branches(alpha, faces, phi)
                lifted = phi + l.TURN * b
                m.prior.close(np.exp(1j * lifted), np.exp(1j * phi))
                m.prior.close(l.branches(alpha, faces, lifted), 0)
