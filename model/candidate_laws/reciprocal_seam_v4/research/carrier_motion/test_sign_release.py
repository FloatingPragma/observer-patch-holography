"""Direct four-holder checks and a test of transfer without a location input."""

from itertools import combinations

import numpy as np
from scipy.linalg import expm

from . import destinations, meeting_source, side_signs, sign_release
from .test_motion import saved


def test_no_conditioning_on_the_branch():
    # Full binary tensor product in site order (launch, neighbour) twice.
    words = np.arange(16)
    eye = np.eye(16)

    def swap(i, j):
        diff = ((words >> i) ^ (words >> j)) & 1
        return eye[words ^ (diff * ((1 << i) + (1 << j)))]

    u = expm(-1j * np.pi / 4 * (2 * eye - swap(3, 2) - swap(1, 0)))
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])

    def product(i, j, t):
        a = np.array([[1]])
        for k in range(4):
            a = np.kron(a, x if k == i else t if k == j else np.eye(2))
        return a

    obs = np.array([product(i, j, t) for i in (0, 1) for j in (2, 3) for t in (x, y)])
    controls = saved("sign_release")["trials"]
    for s in (1, -1):
        psi = (eye[8] + 1j * s * eye[2]) / np.sqrt(2)
        diagonal = np.diag(abs(psi) ** 2).astype(complex)
        for n in range(3):
            answer = 2 * np.real((obs @ psi) @ psi.conj())
            expected = np.array(controls[0][3][n]).ravel()
            np.testing.assert_allclose(answer, s * expected, atol=1e-13, rtol=0)
            # Which-arm recording destroys the contrasts, even at the
            # second stop where both arrival probabilities are restored.
            np.testing.assert_allclose(
                np.trace(obs @ diagonal, axis1=1, axis2=2), 0, atol=1e-13
            )
            psi = u @ psi
            diagonal = u @ diagonal @ u.conj().T
    assert all(t[3] == controls[0][3] for t in controls)


def test_arrival_private_signs_and_controls():
    assert sign_release.run() == saved("transfercheck")
    src, _, menu = destinations.read()
    reg = meeting_source.read()
    late = saved("sign_release")
    assert src["manifest_sha256"] == late["manifest_sha256"]
    # No geometry enters this check. Follow the measured local partner
    # at the other end of each bridge and compare the aperture directly.
    other = {a: b for row in reg["links"] for a, b in (row, row[::-1])}
    survey = {tuple(sorted(t)): k for k, *t in reg["teams"][1]}
    arrivals = {
        k: tuple(sorted(other[v] for v in pair)) for k, *pair in reg["teams"][0]
    }
    assert sum(t in survey for t in arrivals.values()) == 28
    planes = [set(np.array(plane).flat) for plane in late["receiver"]]
    receivers = set.union(*planes)
    assert len(receivers) == 39 and len(set.intersection(*planes)) > 0
    grid = saved("destinations")["grid"]["reports"]
    early = side_signs.read()
    ok = miss = 0
    for case in late["cases"]:
        for bank, (ref, windows, secret) in enumerate(case):
            k = grid[early["banks"][bank]["check_after_decoding"][ref][0]]
            a, b = arrivals[k]
            assert {a, b} == {other[v] for v in menu["reports"][k][1]}
            # All recorded pairs are side pairs, even in the two
            # success cases. Sum signs along paths of matching names.
            known = {}
            for p, section in enumerate(late["receiver"]):
                values = iter(side_signs.unpack(windows[p], 1)[0].tolist())
                for j, (left, right) in enumerate(section):
                    i, t = divmod(j, 8)
                    if i in (0, 6) or t in (0, 7):
                        assert (a, b) != tuple(sorted((left, right)))
                        answer = next(values)
                        assert known.setdefault((left, right), answer) == answer
            fixed = {a: 0}
            for _ in range(len(receivers)):
                for (v, w), q in known.items():
                    if v in fixed:
                        fixed[w] = q ^ fixed[v]
                    if w in fixed:
                        fixed[v] = q ^ fixed[w]
            for i, j in combinations(fixed, 2):
                if fixed[i] ^ fixed[j] == secret ^ (side_signs.ALL if bank else 0):
                    assert {i, j} == {a, b}
            if b in fixed:
                assert fixed[b] == secret ^ (side_signs.ALL if bank else 0)
                ok += 1
            else:
                assert a not in receivers or b not in receivers
                miss += 1
    assert ok == 4 and miss == 6
