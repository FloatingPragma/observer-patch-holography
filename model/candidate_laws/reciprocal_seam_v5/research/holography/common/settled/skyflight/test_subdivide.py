from math import atanh, tanh

import numpy as np

from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skyflight import (
    subdivide as s,
)


def test_relative():
    for w in s.u.WORDS:
        r = s.u.f.balls.echo(w)[0]
        assert abs(2 * s.u.joint(w)[0].sum() - 1 - r) < 1e-13
        for n in (1, 2, 16, 128):
            row = s.limit(r, n)
            steps = np.diff([atanh(r * i / n) for i in range(n + 1)])
            assert abs(sum(map(tanh, steps)) / n - row["contrast"]) < 1e-13
            assert row["lower"] - 1e-13 <= row["delay"] <= row["upper"] + 1e-13


def test_control():
    r = 7 / 8
    d = s.limit(r, 16, True)
    assert abs(d["contrast"] - r / (16 - r * r * 255 / 48)) < 1e-13
    assert d["delay"] < 1.18
    assert 1.35 < s.limit(r, 16)["delay"] < 1.355
    assert s.gaps(np.array([1, 2, 2, 4, 5]), 2) == 2


def test_trial():
    result = s.run()
    coarse, fine, redraw = result["trial"]
    assert coarse["last_date"] < fine["last_date"] < redraw["last_date"]
    assert coarse["delay"] > fine["delay"] > redraw["delay"]
    for item, expected in zip(
        result["trial"], result["forecasts"][-1]["rows"][:3], strict=True
    ):
        assert abs(item["attempts"] / s.u.N - expected["pairs_per_report"]) < 0.02
        assert abs(item["delay"] - expected["delay"]) < 0.1


def test_written_ray():
    sky = s.u.f.s
    for word in s.u.WORDS:
        p = s.u.joint(word)[0].sum()
        for i in range(17):
            w = 0.5 + i / 16 * (p - 0.5)
            obs = []
            for axis in "XYZ":
                code, yes, no = sky.analysis(2, axis)
                signs = []
                for site in (2, 3):
                    a = s.u.f.swap(0, site)[:, 0]
                    prob = abs(sky.product(code) @ a) ** 2
                    signs.append(prob[yes].sum() - prob[no].sum())
                obs.append(np.dot([w, 1 - w], signs))
            assert np.allclose(obs, (0, 0, (2 * p - 1) * i / 16), atol=1e-13, rtol=0)
