"""Direct operator margins for the entire low band and short phase averaging."""

import json
from pathlib import Path

import numpy as np

from . import low_four as f

ERR = 1e-5


def least(x):
    return np.linalg.eigvalsh(x).min()


def test_four():
    data = json.loads(Path(f.__file__).with_suffix(".json").read_bytes())
    f.verify(f.read(), data)
    for row in f.panels():
        for name, lower in dict(
            even=0.598, adjacent=0.107, same=0.081, N=0.0087, P=0.0023
        ).items():
            assert least(row[name]) > lower + ERR
        assert least(row["same"]) + ERR < 0.0835
        assert least(-row["determinant"]) > -0.0262 + ERR
        assert least(-row["neutral_cut"]) > -0.0206 + ERR
        for n in "NP":
            seq = [row[n + str(i)] for i in range(3)]
            assert min(map(least, seq)) > 0.0003 + ERR
            assert np.linalg.norm(sum(seq) - row[n]) < 1e-12
        assert least(row["P_core"] - 0.04 * row["P"]) > 2 * ERR
        assert min(np.diag(row["N_core"] - 0.02 * row["N"]).real) > 2 * ERR
        assert min(np.diag(-row["N_shell"] - 0.05 * row["N"]).real) > 3 * ERR
        assert min(row["same"].diagonal().real) > 0.116 + ERR
    core, shell = data["controls"]
    assert core["rates"]["N_core"] < -0.002 * data["unit"]
    assert shell["rates"]["N_shell"] > 0.004 * data["unit"]


def test_profile_clock():
    bank = list(f.panels())
    frames = f.f.four()
    end = f.s.Guide().layer(f.s.LAYERS[-1]) @ frames[-1]
    z = np.diag(frames[0].conj().T @ end)
    z = z / abs(z)
    assert np.linalg.norm(end - frames[0] * z) < 1e-10
    c = z[None, :] * z.conj()[:, None]
    q = np.array([row["N"] for row in bank])
    centre = np.array([row["N_core"] for row in bank])
    minus = -np.array([row["N_shell"] for row in bank])
    for n in range(1, 14):
        scale = np.mean(c ** np.arange(n)[:, None, None], axis=0)
        if n < 13:
            assert least(scale * minus) < -0.00019
        else:
            assert least(scale * (centre - 0.01 * q)) > 2 * ERR
            assert least(scale * (minus - 0.005 * q)) > 3 * ERR
