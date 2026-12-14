"""Independent local, remote and two colour step comparisons."""

import json
import numpy as np

from . import shell_signs as m
from .history_check import compare
from .test_contact_clock import native
from .test_stress_balance import chain


DATA = json.loads(m.OUT.read_bytes())


def test_followups():
    compare(
        m.read(),
        DATA,
        (
            "first",
            "repeat",
            "local",
            "remote",
            "energy",
            "pressure",
            "flux",
            "rest",
            "directional",
        ),
    )
    for sample in DATA["trials"].values():
        for origin in sample["moments"]:
            assert max(abs(np.array(origin["local"]) + origin["remote"])) <= 1


def mean(z, p):
    return np.einsum("i,kij,j->k", z.conj(), p, z).real


def test_native_origins_and_two_quadratures():
    # Rebuild both unprobed launches with the actual matched turns and
    # use the operators of the next two contacts instead of hit decoding.
    a, b = native()
    t = DATA["trials"]
    controls = [np.eye(243)[:, int(w, 3)] for w in ("00111", "11100")]
    turns = list(chain(5, 3))
    for side, v in zip(
        ("left", "right"), (controls[0], a.conj().T @ controls[1]), strict=True
    ):
        for i, g in enumerate((a, b)):
            _, (q, mom, _, _, d) = turns[i]
            _, (q1, mom1, *_) = turns[1 - i]
            u = g @ v
            e = (mean(v, q) + mean(u, q1)) / 2
            f = (mean(v, mom) + mean(u, mom1)) / 2
            s = e - 2 * mean(v, d)
            for x, key in zip((e, s, f), m.FIELDS, strict=True):
                assert abs(x - np.array(t[side][key][i]) / m.UNIT).max() < 1e-13
            v = u


def test_snapshot_and_phase_contractions():
    data = DATA["trials"]

    def diff(side, baseline="uniform_word"):
        return np.array(
            [np.array(data[side][key]) - data[baseline][key] for key in m.FIELDS]
        )

    le, ls, lf = diff("left")
    re, rs, rf = diff("right")
    e, s, f = diff("psi", "reference")
    assert np.array_equal(le[0], np.array([0, 1, 1, 0, 0]) * m.UNIT)
    assert np.array_equal(re[1], le[0, ::-1])
    assert np.array_equal(le[0], ls[0]) and np.array_equal(re[1], rs[1])
    assert not (lf[0].any() or rf[1].any() or f.any())
    assert abs(3 * e - le[0] - re[1]).max() <= 3
    assert abs(3 * (e + s) - np.stack([le[0] + ls[0], re[1] + rs[1]])).max() <= 4
    assert abs(3 * (e - s) - 2 * np.stack([re[0] - rs[0], le[1] - ls[1]])).max() <= 4
    assert lf[1].any() and rf[0].any()


def test_survey_and_outward_shift():
    data = DATA["trials"]
    k = np.array([5, -8, 3])

    def moments(case, j, baseline="uniform_word"):
        def read(which):
            y = data[which]["moments"][j]
            return np.array([y["rest"], y["pressure"]])

        return read(case) - read(baseline)

    for j, case in enumerate(("left", "right")):
        vals = moments(case, j)
        assert (vals == m.UNIT * np.array([6, 42, 102])).all()
        target = moments("psi", j, "reference")
        assert (target == m.UNIT * np.array([[4, 28, 68], [0, 0, 0]])).all()
        assert not (target @ k).any()
    assert moments("outer", 0)[0] @ k == 90 * m.UNIT


def test_boost_gaps_with_remote_readout():
    data = DATA["trials"]
    # These are comparisons of receivers on separate preparations.
    for j, (near, far) in enumerate([("left", "right"), ("right", "left")]):

        def survey(name, zero="uniform_word"):
            def read(n):
                return np.array(data[n]["moments"][j]["directional"]) / m.UNIT

            return read(name) - read(zero)

        t = survey("psi", "reference")
        for y, scale in [(t - survey(near) / 3, 1), (t - 2 * survey(far) / 3, 4)]:
            a, back, b, c = y
            assert abs(b - scale * a).max() < 1e-9
            assert abs(c - scale * b).max() < 1e-9
            f = 4 * (back - b) / 15
            assert abs(f - (21 * a - 25 * b + 4 * c) / 15).max() < 1e-9
            assert abs(4 * (a - c) / 15 - scale * f).max() < 1e-9
        wrong = t - survey("outer") / 3
        assert abs(wrong[2] - wrong[0]).max() > 1


def test_midpoint_excludes_two_aliases_on_their_respective_controls():
    from fractions import Fraction as F
    from .test_mixed_shell import map_integer
    from .test_snapshot_split import CENTRES, SHIFT

    s = F(9, 4)
    # Smooth bumps see an affine kernel on their entire supports here.
    added = sum(max(s - c, 0) * w for c, w in zip(CENTRES, SHIFT, strict=True)) / 3
    assert added == F(7, 120) and F(9, 16) * added == F(21, 640)
    numer, den = map_integer()
    masses = numer @ [1, 1, 0]
    forecast = sum(
        6 * F(int(n), int(den)) * max(s - F(k, 100), 0)
        for k, n in zip((1, 101, 401, 250), masses, strict=True)
    )
    assert forecast - 21 == F(680, 9867)
    # The five-address instrument is algebraically an interpolation
    # for every slot at this radius, including the wrong-source control.
    for v in (0, 0.6, -0.6):
        panel = m.t.sb.tickets(v) * np.arange(1, 4)[:, None]
        mid = (7 * panel[0] + 5 * panel[1]) / 12
        assert np.allclose(
            mid, 6 * (1.25 * (panel[1] - 4 * panel[0]) / 18 + 2.25 * panel[0] / 6)
        )
    assert (7 * 4 + 5 * 28) / 12 == 14 and (7 * 6 + 5 * 42) / 12 == 21


def test_scale_sequence_elementwise(monkeypatch):
    # Use a small scale even on regression so Python list repetition is bounded.
    monkeypatch.setattr(m, "UNIT", 4)
    assert m.pack([0.25, -0.5, 1.0]) == [1, -2, 4]
