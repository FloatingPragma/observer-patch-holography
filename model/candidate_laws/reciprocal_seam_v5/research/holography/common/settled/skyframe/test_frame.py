import json
from fractions import Fraction as F

import numpy as np
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skyframe import (
    frame as f,
)


def amplitude(word):
    # Exact Gaussian integers, denominator 2^length.
    w = [1, 0, 0]
    for k in map(int, word):
        a, b = w[k : k + 2]
        w = [2 * x for x in w]
        w[k : k + 2] = [a + b - 1j * (a - b), a + b + 1j * (a - b)]
    return w[0] / 2 ** len(word)


def test_contacts():
    for words, hi, lo in zip(
        f.WORDS, ((15 - 3j) / 16, 1), ((5 - 1j) / 16, 1 / 2), strict=True
    ):
        assert tuple(map(amplitude, words)) == (hi, lo)
        k = f.filter_matrix(words)
        assert np.max(abs(k / k[1, 1] - np.diag([hi / lo, 1]))) < 1e-13


def test_pair_invariant():
    for ratio in (F(3), F(2)):
        a = (ratio + 1 / ratio) / 2
        b = (ratio - 1 / ratio) / 2
        for i in range(-8, 9):
            for j in range(-8, 9):
                x, y = F(i, 8), F(j, 8)
                assert (a + b * x) * (a + b * y) - (b + a * x) * (
                    b + a * y
                ) == 1 - x * y
        assert a * a - b * b == 1


def test_visibility():
    for i, w in enumerate(f.WORDS):
        k = f.filter_matrix(w)
        vis = f.visible(k, abs(np.linalg.det(k)))
        assert [v["past_visible"] for v in vis] == [False, True, bool(i), bool(i)]
        assert [v["slice_visible"] for v in vis] == [bool(i), bool(i), True, True]
    mixed = f.controls(f.filter_matrix(f.WORDS[0]))
    assert (
        abs(mixed[1]["same_ray_z"] + 0.25) < 1e-12
        and abs(mixed[1]["accepted_z"] - 0.125) < 1e-12
    )


def test_replay():
    report = f.run()
    saved = json.loads((f.HERE / "result.json").read_text())
    for b, o in zip(report["banks"], saved["banks"], strict=True):
        for name, records in b["survey"].items():
            assert records["counts"] == o["survey"][name]["counts"]
            assert records["bright_counts"] == o["survey"][name]["bright_counts"]
        assert abs(b["gain_from_double"] - b["gain"]) < 0.001
        assert b["opposed_tag_mean"] > 0.25
        for c in b["comparisons"].values():
            assert c["sample"]["max_null_product_error"] < 0.004
            assert c["sample"]["max_radius_error"] < 0.01
        t = b["clock"]
        arms = ("baseline", "observer_DB", "accepted_only")
        assert [t[a]["ticks"] for a in arms] == [o["clock"][a]["ticks"] for a in arms]
        assert abs(t["predicted_lapse"] - t["observer_DB"]["lapse"]) < 0.01
        assert abs(t["predicted_lapse"] - t["accepted_only"]["lapse"]) > 0.15
        mirror = b["mirror_clock"]
        assert abs(mirror["predicted_lapse"] - mirror["to_AC"]["lapse"]) < 0.003
