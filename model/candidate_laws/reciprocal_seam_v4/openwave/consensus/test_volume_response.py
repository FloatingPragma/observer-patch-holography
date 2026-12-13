"""Independent checks of the sharp geometry test and two-way pulse comparison."""

import json
from pathlib import Path
import numpy as np

from . import volume_response as v


def test_replay():
    result = v.read()
    saved = json.loads(Path(v.__file__).with_suffix(".json").read_bytes())
    v.check(result, saved)
    assert 0.0014 < result["entropy_gain"] < 0.00141
    rows = result["trials"]
    for j in (0, 1):
        assert abs(rows["reference"][j]["contrast"] - 25 / 104) < 1e-13
        assert abs(rows["full_mixture"][j]["contrast"] - 1 / 4) < 1e-13
        for key in ("A", "B"):
            a, b = [rows[key + side][j] for side in ("_plus", "_minus")]
            diff = a["reference_and_tag"][-1][1] - b["reference_and_tag"][-1][1]
            assert abs(diff - (key == a["pair"]) / 104) < 1e-13


def test_joint_coverage():
    # All matrix units, complexifying the real Hermitian space. Rank modulo a
    # prime gives a lower bound over the rationals. Nine common units cap it.
    p = np.rint(6 * v.a.triple()).astype(np.int64)
    assert (p @ p == 6 * p).all()
    eyes = np.eye(3, dtype=np.int64)
    rows = []
    for unit in np.eye(81, dtype=np.int64).reshape(81, 9, 9):
        for op in (np.kron(eyes, unit), np.kron(unit, eyes)):
            rows.append((p @ op @ p).ravel())
    m = np.asarray(rows) % 101
    rank = 0
    for i in range(m.shape[1]):
        nz = np.flatnonzero(m[rank:, i])
        if not nz.size:
            continue
        k = rank + nz[0]
        m[[rank, k]] = m[[k, rank]]
        m[rank] *= pow(int(m[rank, i]), -1, 101)
        m[rank + 1 :] -= m[rank + 1 :, i, None] * m[rank]
        m[rank + 1 :] %= 101
        rank += 1
    assert rank == 153


def test_entire_response_operator():
    # No use of the contrast or restriction to invariant inputs. Build each
    # Heisenberg detector from permutations of three qutrits, in reverse order.
    p = np.array(list(v.settings()))
    np.testing.assert_allclose(
        sum(np.kron(x, x) for x in p), np.eye(9) + v.a.S, rtol=0, atol=2e-14
    )
    grid = np.arange(27).reshape(3, 3, 3)
    sa, sb = [np.eye(27)[grid.swapaxes(i, i + 1).ravel()] for i in (1, 0)]
    u, w = [(np.eye(27) + 1j * s) / np.sqrt(2) for s in (sa, sb)]
    for j, steps in enumerate(([u, w, u], [u, w])):
        effect = np.zeros((9, 9), dtype=complex)
        for x in p:
            det = np.kron(np.eye(9), x) if j == 0 else np.kron(x, np.eye(9))
            for gate in reversed(steps):
                det = gate.conj().T @ det @ gate
            d = x - np.eye(3) / 3
            if j == 0:
                q = np.einsum("ij,jaib->ab", d, det.reshape(3, 9, 3, 9))
            else:
                q = np.einsum("ij,ajbi->ab", d, det.reshape(9, 3, 9, 3))
            effect += q / 8
        np.testing.assert_allclose(effect, (np.eye(9) + 3 * v.a.ODD) / 8, atol=1e-14)


def test_fixed_central_record_and_failed_relay():
    ref, shifts = v.prepare()
    u, w = v.a.layer_matrices()
    for direction in shifts:
        state = ref + v.STEP * direction
        for gate in [np.eye(27), u, w, u, w]:
            state = gate @ state @ gate.conj().T
            central = np.einsum("ijkihk->jh", state.reshape((3,) * 6))
            np.testing.assert_allclose(central, np.eye(3) / 3, atol=1e-14, rtol=0)
    for j in (0, 1):
        for disabled in ([u, np.eye(27)], [np.eye(27), w]):
            trials = v.detect(v.a.pair(ref, j), j, disabled)
            np.testing.assert_allclose(trials, 1 / 3, rtol=0, atol=1e-14)


def test_odd_probability_is_not_full_entropy():
    ref, shifts = v.prepare()
    a, b = [v.a.pair(ref + v.STEP * x, 1) for x in (shifts[1], v.a.variation())]
    assert abs(np.trace((a - b) @ v.a.ODD)) < 1e-14
    s, t = [np.linalg.eigvalsh(x) for x in (a, b)]
    assert t @ np.log(t) - s @ np.log(s) > 0.001


def test_local_repeat_rates_recover_both_shifts():
    ref, (du, dv) = v.prepare()
    a, b = v.a.layer_matrices()
    marks = [np.kron(np.eye(3), np.kron(v.a.project(x), np.eye(3))) for x in np.eye(3)]

    def repeat(rho, gate):
        # Both readings are at holder 16. Sum the three same-colour outcomes.
        return sum(np.trace(p @ gate @ p @ rho @ p @ gate.conj().T).real for p in marks)

    r0 = (3 - 4 / 13) / 4
    for i, j in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, -1)):
        u, w = i * v.STEP, j * v.STEP
        rho = ref + u * du + w * dv
        ra, rb = repeat(rho, a), repeat(a @ rho @ a.conj().T, b)
        np.testing.assert_allclose(
            [ra - r0, rb - r0], [-u / 4, (u - 10 * w) / 88], atol=1e-14, rtol=0
        )
        first = 4 * (r0 - ra)
        second = (first - 88 * (rb - r0)) / 10
        np.testing.assert_allclose([first, second], [u, w], atol=1e-14, rtol=0)
