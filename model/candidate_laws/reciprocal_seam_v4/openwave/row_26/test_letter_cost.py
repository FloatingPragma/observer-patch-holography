"""Test the full colour instruments, the live channel and the apparatus controls."""

from fractions import Fraction as F
from itertools import product
import json
import numpy as np

from . import letter_cost as exp
from . import patch_action

s = exp.six


def test_records_and_orders():
    data = exp.read()
    assert data == json.loads(exp.OUT.read_bytes())
    assert data["used"] == [108, 396, 832]
    assert data["central_inner"]["site_483_marker"] == "2047/6144"
    for a in range(1, 5):
        rows = data["release"][str(a)]
        assert [F(r["marker"][a]) for r in rows[:4]] == [1, F(1, 2), F(1, 4), 0]
        assert all(F(r["Q"]) == 3 for r in rows)
        assert [F(r["active_odd"]) for r in rows[:3]] == [F(1, 2), F(1, 2), F(3, 8)]
        u = np.eye(6)
        for n, r in enumerate(rows):
            v = u[:, a]
            op = patch_action.scores((n + 1) % 2).sum(axis=0)
            assert abs(v.conj() @ op @ v - 3) < 1e-13
            assert abs(np.linalg.norm(op @ v) ** 2 - 9 - [4, 3, 3, 4][a - 1]) < 1e-13
            np.testing.assert_allclose(
                abs(v) ** 2, list(map(float, map(F, r["marker"]))), atol=1e-14
            )
            u = (s.B if n % 2 else s.A) @ u
    for edge in (0, 5):
        assert np.isclose(abs((s.A @ s.B @ s.A)[edge, edge]) ** 2, 0.5)


def test_full_channel():
    # Evolve all actual words in the three charge-matched colours.
    # A common basis change commutes with every swap.
    for sender, blank, letter in product(range(1, 5), range(3), range(3)):
        labels = [blank] * 6
        labels[sender] = letter
        v = np.zeros(729, complex)
        v[s.GRID[tuple(labels)]] = 1
        for link in (1, 3, 0, 2, 4, 1, 3):
            v = (v + 1j * v[s.SWAP[link]]) / (1 + 1j)
        for k in np.flatnonzero(abs(v) > 1e-12):
            output = list(np.unravel_index(k, (3,) * 6))
            assert output.pop(sender) == blank
            # No knowledge of a random common blank required.
            y = next((x for x in output if output.count(x) == 1), output[0])
            assert y == letter
            assert output.count(blank) == 4 + int(blank == letter)
    # Control: dephase immediately after A on 34. No exact return.
    marked = np.diag(abs(s.A[:, 3]) ** 2)
    onward = s.A @ s.B
    # Two separate paths contribute 1/8 each after the location read.
    assert np.allclose(abs(onward[3, [3, 4]]) ** 2, [1 / 4, 1 / 4])
    assert np.isclose((onward @ marked @ onward.conj().T)[3, 3], 1 / 4)


def test_source_marginals_and_averaged_response():
    # Contract the six-colour marker words in the raw reporting bases.
    rays = np.array(list(exp.word.m.settings())).reshape(4, 3, 3, 3)
    letters = np.eye(3)[np.eye(6, dtype=int)]
    raw = json.loads(exp.OUT.read_bytes())
    meters = exp.word.effects()
    for name, rho in s.launches():
        delta = rho - s.EYE / 6
        full = np.zeros(3)
        for (edge, prior), count in exp.tickets().items():
            sender = exp.site_of_sender(edge)
            leader = 2 * edge + 1 - sender
            v = s.T[edge] @ (s.EYE if prior < 0 else s.T[prior])
            change = v @ delta @ v.conj().T
            measured = exp.joint(delta, edge, prior, meters[1])
            temporal = exp.joint(delta, edge, prior, meters[0])
            np.testing.assert_allclose(
                measured[..., 1].sum(axis=-1).mean(),
                temporal[..., 1].sum(axis=-1).mean(),
                atol=1e-13,
            )
            pair = change.copy()
            for i in set(range(6)) - {leader, sender}:
                pair *= letters[:, i] @ letters[:, i].T
            for k, basis in enumerate(rays):
                left, right = [
                    np.array([letters[:, i] @ t @ letters[:, i].T for t in basis])
                    for i in (leader, sender)
                ]
                xy = np.einsum("ij,xji,yji->xy", pair, left, right).real
                for h, sign in enumerate((1, -1)):
                    table = np.array(
                        [
                            [xy[x, (x + j * sign) % 3] for j in range(3)]
                            for x in range(3)
                        ]
                    )
                    np.testing.assert_allclose(measured[k, h], table, atol=1e-13)
                if (edge, prior) == (2, -1) and name == "inner":
                    for axis in (0, 1):
                        assert np.max(abs(xy.sum(axis=axis))) < 1e-13
            p = 1 / 9 + float(exp.H) * measured
            reduced = np.stack((p[..., 1], p[..., 0] + p[..., 2]), axis=-1)
            entropy = exp.word.entropy(reduced)
            score = 3 * (1 - p[..., 1].sum(axis=-1))
            full += (
                count * ((entropy + np.log(2) * score / 3 - np.log(9)).mean()) / exp.N
            )
        for w, row in zip(full, raw["regional"][name], strict=True):
            assert abs(w + row["short_KL_piconats"] / exp.SCALE) < 6e-13
            assert F(row["blank_same_Q_slope"]) == -2 * F(row["recovered_Q_slope"])
            assert F(row["uniform_blank_Q_slope"]) == 0


def test_independent_contact_prediction():
    from ..row_23 import turn_scale as clock

    calibration = json.loads(clock.OUT.read_bytes())
    low, high = clock.infer({k: calibration["rows"][k] for k in ("-3", "5")})["g"]
    assert max(abs(low - np.pi / 4), abs(high - np.pi / 4)) < 6.4e-8
    assert 4 * (6.4e-8) ** 2 < 1.64e-14
    for g in (low, high, 0.72, np.arctan(4 / 3), np.pi / 2):
        psi = s.EYE[3].astype(complex)
        for k in (1, 3, 0, 2, 4, 1, 3):
            psi += np.expm1(-2j * g) * (s.P[k] @ psi)
        assert abs(abs(psi[3]) ** 2 - (np.cos(g) * np.cos(2 * g)) ** 2) < 1e-14
    # A whole swap passes the count-three null while missing the earlier read.
    assert abs(np.cos(np.pi / 2)) ** 2 < 1e-15
    assert np.cos(low) ** 2 < 0.50000007 and np.cos(high) ** 2 > 0.49999993


def test_unread_letter_and_remote_quadratures():
    # The five-holder output preserves a full, possibly entangled qutrit.
    # 0 means the blank colour in this test. 1 and 2 are the two completions.
    words = s.GRID
    code = np.zeros((729, 3), complex)
    code[words[0, 0, 0, :, 0, 0], np.arange(3)] = 1
    for i in (1, 3, 0, 2, 4, 1, 3):
        code = (code + 1j * code[s.SWAP[i]]) / (1 + 1j)
    np.testing.assert_allclose(code.conj().T @ code, np.eye(3), atol=1e-14)
    assert not np.any(code[words[:, :, :, 1:, :, :].ravel()])
    # Erase which of the two nonblank alternatives was used, then compare with marking.
    for sign in (1, -1):
        ray = np.array([0, 1, sign]) / np.sqrt(2)
        v = code @ ray
        station = np.moveaxis(v.reshape((3,) * 6), 4, 0).reshape(3, -1)
        hit = np.linalg.norm(np.array([0, 1, 1]) @ station / np.sqrt(2)) ** 2
        assert abs(hit - (1 + sign) / 4) < 1e-14
    # Also compare coherent blank vs nonblank. Site 4 carries amplitude (1−i)/2.
    for phase, want in [(1, 3 / 4), (-1, 1 / 4), (1j, 3 / 4), (-1j, 1 / 4)]:
        v = code @ np.array([1, phase, 0]) / np.sqrt(2)
        station = np.moveaxis(v.reshape((3,) * 6), 4, 0).reshape(3, -1)
        hit = np.linalg.norm(np.array([1, 1, 0]) @ station / np.sqrt(2)) ** 2
        assert abs(hit - want) < 1e-14
