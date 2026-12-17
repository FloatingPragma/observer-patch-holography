"""The first pilot cannot see the signed change. Two identify it."""

import json

import numpy as np

from . import pairs as q


def test_one_or_two():
    f = q.p.settings()[-1]
    v, tab = q.latent(f, False)
    passed, b = q.p.observe(f, False)
    b /= float(f.gain)
    assert passed > 0
    for shuffled in [False, True]:
        moments = []
        for i, j in q.IJ:
            data = q.public(q.questions(v, tab, i, j, shuffled))
            np.testing.assert_allclose(
                data.sum(axis=1), [[0.25, 0.25, 0.5]] * 2, atol=2e-14
            )
            change = (data[0] - data[1]).reshape(2, 2, 3)
            for axis in [0, 1]:
                assert np.max(abs(change.sum(axis=axis))) < 1e-14
            obs = change[:, :, :2].sum(axis=2).ravel()
            moments.append(obs @ np.prod(q.POLAR, axis=1) * 18 / float(f.gain) ** 2)
        coeff = q.operators() @ moments
        t = np.array([b[i] * b[j] for i, j in q.IJ])
        np.testing.assert_allclose(coeff[:6], t * int(not shuffled), rtol=0, atol=2e-12)


def test_blind_replay():
    data = json.loads((q.HERE / "pairs.json").read_text())
    q.e.replay(q.run(), data)
    for kind in ("ray", "mixture", "shuffle"):
        for game, f in zip(data[kind], q.p.settings(), strict=True):
            n = np.array(f.normal, float)
            v = np.array([0.6, 0.8, 0]) if kind == "ray" else np.zeros(3)
            b = v + n[1:] * (1 + v @ n[1:] / (1 + n[0]))
            if kind == "shuffle":
                b *= 0
            ideal = (
                [b[i] * b[j] for i, j in q.IJ]
                + [b @ b, b @ b - 6 * (b @ [0.5, 0.5, 0]) ** 2]
                + [0] * 6
            )
            obs, err = q.infer(game, f).T
            assert (abs(obs - ideal) < err).all()
    bank = [
        q.infer(data[key][-1], q.p.settings()[-1])
        for key in ("ray", "mixture", "shuffle")
    ]
    assert bank[0][7].sum() < 0
    assert bank[1][7, 0] - bank[1][7, 1] > 0
    assert 2 * 33 * 14 * np.exp(-q.X) < 3e-10
