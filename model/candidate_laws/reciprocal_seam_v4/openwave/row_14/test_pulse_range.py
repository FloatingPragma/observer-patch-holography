"""Enclose both extrema using integer Hermitian minors on nine readings."""

import json
from pathlib import Path

import sympy as sp

from . import pulse_range as m
from ...runner import check

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay_and_separate_launch():
    check(m.read(), DATA)
    prior = json.loads(Path(m.p.__file__).with_suffix(".json").read_bytes())
    x = m.p.e.m.ARMS["left"]
    for name, g in DATA["observations"].items():
        for metric, bank in g.items():
            key, t = metric.rsplit("_", 1)
            reference = prior["signed"][t][name][key]
            assert abs(x @ m.recover(bank) @ x - reference) < 2e-10


def test_exact_bounds():
    obs = DATA["observations"]
    assert obs["plus"]["pass_rate_64"] == obs["minus"]["pass_rate_64"]
    for key, low, high in [
        ("radius_gap_64", -7872395, 37240330),
        ("broad_excess_64", -1236999, 5916514),
        ("pass_rate_66", 323716, 2168745),
    ]:
        v = [a - b for a, b in zip(obs["plus"][key], obs["minus"][key], strict=True)]
        a = sp.diag(*v[:3]) * 2
        for n, (i, j) in enumerate(m.PAIRS):
            z = v[i] + v[j]
            a[i, j] = 2 * v[3 + 2 * n] - z + sp.I * (z - 2 * v[4 + 2 * n])
            a[j, i] = sp.conjugate(a[i, j])
        for b in (a - 2 * low * sp.eye(3), 2 * high * sp.eye(3) - a):
            assert all(b[:j, :j].det() > 0 for j in (1, 2, 3))
            assert (b - 2 * sp.eye(3)).det() < 0
        if key != "pass_rate_66":
            assert v[0] < -1000000 and v[1] > 1000000
    for word in ("split_at_0", "split_at_40"):
        y = json.loads(Path(m.p.__file__).with_suffix(".json").read_bytes())[word]["66"]
        assert y["plus"]["pass_rate"] - y["minus"]["pass_rate"] < -0.000014
