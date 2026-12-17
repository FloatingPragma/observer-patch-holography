"""Check the opening, entropy, conditioning, blind transfer and held readings."""

import json
from collections import Counter
from fractions import Fraction as F

import numpy as np
import pytest
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.stationarity import (
    ceiling as s,
)


@pytest.fixture(scope="module")
def data():
    receipt = s.study()
    assert receipt == json.loads((s.HERE / "ceiling.json").read_text())
    return receipt


def test_archive_and_conditioning(data):
    assert (
        data["manifest"]
        == "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
    )
    assert data["raw_records"] == 1536 and data["terminal"] == 1150
    assert (
        data["archived_guard"] == "212"
        and data["observed"] == data["variants"][-1]["fields"]
    )
    assert sum(n for _, n in data["words"]) == 8192
    subset = lambda f: tuple(f[i] for i in data["trees"][0])
    accepted = [
        (f, n) for f, n in data["words"] if subset(f) == subset(data["observed"])
    ]
    assert Counter(n for f, n in accepted) == {16: 2, 12: 2}
    assert F(sum(n for _, n in accepted), 8192) == F(7, 1024)
    assert len({subset(f) for f, _ in data["words"]}) == 184


def test_guard_visibility_and_selection(data):
    # Each of the three exterior digits is necessary within this monitor family.
    words = data["variants"][0]["guards"]
    assert len(set(words)) == 4
    for i in range(3):
        assert len({w[:i] + w[i + 1 :] for w in words}) == 3
    # Redistributing two hidden guard masses preserves the probabilities of every
    # field-tag probe but breaks the equality of load readouts at 1118.
    u = {w: F(1, 4) for w in words}
    v = dict(u)
    v["221"] += F(1, 8)
    v["212"] -= F(1, 8)
    assert sum(u.values()) == sum(v.values()) == 1
    assert v["221"] - u["221"] == F(1, 8)


def test_finite_ceiling_all_directions(data):
    d = np.array([v["d"] for v in data["variants"]])
    q = d / sum(d)
    work = [F(v["work"]) for v in data["variants"]]
    x = (-7, -9, 16, 0)
    assert sum(w * t for w, t in zip(work, x, strict=True)) == 0
    for j in range(1, 4):
        dx = np.eye(4)[j] - np.eye(4)[0]
        assert abs(dx @ (np.log(d) - np.log(q))) < 1e-14
        assert abs(-dx @ np.log(q) - np.log(4 / 3) * sum(dx[2:])) < 1e-14
        for t in (-1 / 8, 0, 1 / 8):
            r = q + dx * t
            lhs = -r @ np.log(r) + r @ np.log(d)
            assert abs(lhs + r @ np.log(r / q) - np.log(14)) < 1e-14
            if t:
                assert lhs < np.log(14) - 0.01
    # The uniform field reference would fail the area multiplicity tangent.
    assert abs((np.log(d) - np.log(0.25)) @ dx) > 0.28


def test_mixture_inverse_and_held(data):
    instrument = data["survey"]
    assert instrument["union_failure_bound"] < 8e-14
    for record in instrument["cohorts"].values():
        r = s.infer(instrument["basis"], record["train"])
        assert np.max(abs(r - record["recovered"])) < 1e-9
        assert (
            np.max(abs(np.array(record["held"]) / s.N - record["predicted_held"]))
            < 1.4e-4
        )
        assert (
            np.max(
                abs(
                    np.array(record["held_singles_796_1118"]) / s.N
                    - record["predicted_singles_796_1118"]
                )
            )
            < 3.6e-5
        )
    # Duplicating one calibrated visit discards a column of information.
    bad = [instrument["basis"][0]] * 3
    with pytest.raises((np.linalg.LinAlgError, AssertionError)):
        s.infer(bad, instrument["cohorts"]["reference"]["train"])


def test_blind_and_resolving_readings(data):
    cohorts = data["survey"]["cohorts"]

    def diff(prefix, key):
        return (
            np.array(cohorts[prefix + "plus"][key]) - cohorts[prefix + "minus"][key]
        ) / s.N

    leaf, other = diff("same_return_", "held")
    load, exterior = diff("same_return_", "held_singles_796_1118")
    assert abs(leaf) < 2 * s.EPS and other > 0.00075
    assert abs(exterior - 1 / 384) < 2 * s.EPS and abs(load + 1 / 128) < 2 * s.EPS
    assert np.max(abs(diff("", "held_singles_796_1118"))) < 2 * s.EPS
    assert diff("", "held")[0] < -0.0175
