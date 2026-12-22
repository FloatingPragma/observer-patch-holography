import numpy as np

from .instrument import compare, embed, eraser, law, receiver


def test_retain_both_outputs_compared_with_full_two_register_density():
    rng = np.random.default_rng(71)
    a, b = rng.normal(size=(2, 3)) + 1j * rng.normal(size=(2, 3))
    a, b = a / np.linalg.norm(a), b / np.linalg.norm(b)
    source, blank = embed(a, 1), embed(b, 0)
    edge = law.LABELLING[0]
    initial = np.kron(source, blank)
    swap = np.eye(36).reshape(6, 6, 6, 6).swapaxes(0, 1).reshape(36, 36)
    for arm in ("retained", "fresh", "exchange"):
        rows = compare(edge, source, blank, arm)
        for sign, i, j, p, _ in rows:
            projected = (np.eye(36) + sign * swap) @ initial / 2
            state = (
                projected if arm == "retained" else np.linalg.norm(projected) * initial
            )
            kraus = law.seam_kraus(edge, 0.0 if sign == 1 else np.sqrt(2))
            if arm == "exchange":
                state = swap @ np.kron(kraus[j], kraus[i]) @ state
            else:
                state = np.kron(kraus[i], kraus[j]) @ state
            np.testing.assert_allclose(p, np.vdot(state, state), atol=1e-14)
        prob, rho = receiver(rows)
        np.testing.assert_allclose(
            prob, {"fresh": 0, "retained": 0.5, "exchange": 1}[arm], atol=1e-14
        )
        if prob:
            np.testing.assert_allclose(rho, np.outer(a, a.conj()), atol=1e-14)


def test_total_word_support_for_each_branch():
    eye = np.eye(3)
    for sa in range(2):
        for sb in range(2):
            a, b = embed(eye[0], sa), embed(eye[2], sb)
            for arm in ("retained", "fresh", "exchange"):
                branches = compare(law.LABELLING[-1], a, b, arm)
                assert all(p == 0 for _, i, j, p, _ in branches if i + j != sa + sb)


def test_energy_reference_changes_while_every_material_observation_agrees():
    a = np.array([1, 1j, -1]) / np.sqrt(3)
    levels1, emission1 = eraser(a, np.array([0, 0.4, -0.4]), 1.0)
    levels2, emission2 = eraser(a, np.array([0, 0.4, -0.4]), 2.0)
    np.testing.assert_allclose(emission1, emission2)
    np.testing.assert_allclose((levels2 - levels1) @ emission1, 1.0)
