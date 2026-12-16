"""Check unit, register and scale controls separately from the external benchmark."""

from itertools import product
import json
from math import isclose, log, pi

import pytest

from . import codata_area as a


def test_sign_scale_and_independent_estimator(monkeypatch):
    # Derive the worst-case amplification from the actual 16 slopes.
    from . import survey_rank

    _, weights = survey_rank.survey("12356XY")
    assert sum(abs(w) > 1e-14 for w in weights) == 16
    assert 25.83 < sum(abs(weights)) <= a.GAIN
    assert isclose(a.DET, 0.4 - 0.4 / 5**0.5, rel_tol=1e-14)
    # A synthetic held comparison of known T and S. No fitting to any mass.
    t, s = -1 / 120, 1 / 10
    strength = a.inferred_strength(t, s)
    assert isclose(strength, pi / (60 * a.DET))
    assert a.inferred_strength(0, s) == 0
    assert a.inferred_strength(-t, s) == -strength
    with pytest.raises(ValueError):
        a.inferred_strength(t, 0)
    monkeypatch.setattr(a, "NEWTON", (1.0, 0.0))
    assert a.inferred_strength(t, s) == strength
    # If the ruler changes without recalibrating lambda, the inferred strength moves.
    assert isclose(a.inferred_strength(9 * t, s), 9 * strength)


def test_counts_and_standards():
    data = a.report()
    saved = json.loads(a.OUT.read_bytes())
    assert data["counts_sha256"] == saved["counts_sha256"]
    for arm, rec in data["before_B_at_23"].items():
        assert rec == pytest.approx(saved["before_B_at_23"][arm], rel=1e-13, abs=0.0)
        assert 0 < rec["lower_99_nats"] < data["binary_nats"] < rec["upper_99_nats"]
    assert isclose(data["binary_nats"], log(19 / 11) / 6144)
    for k in ("area_gain", "per_chord_gain_bound", "det_gram", "binary_nats"):
        assert isclose(saved[k], data[k], rel_tol=1e-14)
    for name in ("electron", "proton"):
        row = data[name]
        for k, v in row.items():
            assert saved[name][k] == pytest.approx(v, rel=1e-13, abs=0.0)
        ell2 = a.NEWTON[0] * (a.PLANCK / (2 * pi)) / a.LIGHT**3
        assert isclose(
            row["area_loss_per_nat"] * row["reduced_compton_m"] ** 2, 4 * ell2
        )
        assert isclose(
            a.inferred_strength(row["binary_T"], data["binary_nats"]), row["alpha_G"]
        )
        assert 0 < row["per_chord_scale_lower_inputs"] < row["per_chord_sign_scale"]
        assert isclose(row["per_chord_sign_scale_m2"], 3.16474e-76, rel_tol=2e-6)
        assert 2.24e-5 < row["relative_box_radius"] < 2.25e-5
        for signs in product([-1, 1], repeat=4):
            g, m, r, e = (
                x + u * side
                for side, (x, u) in zip(
                    signs, (a.NEWTON, a.ELECTRON, a.MASS_RATIO, a.ALPHA), strict=True
                )
            )
            mass = m * r if name == "proton" else m
            for box, value in [
                ("alpha_G_box", g * mass**2 / (a.PLANCK * a.LIGHT / (2 * pi))),
                ("ratio_box", g * mass**2 / (a.PLANCK * a.LIGHT * e / (2 * pi))),
            ]:
                lo, hi = row[box]
                assert lo * (1 - 1e-14) <= value <= hi * (1 + 1e-14)
    e, p = data["electron"], data["proton"]
    assert isclose(p["alpha_G"] / e["alpha_G"], a.MASS_RATIO[0] ** 2)
    assert isclose(e["alpha_G"], 1.75181e-45, rel_tol=1e-6)
    assert isclose(p["alpha_G"], 5.90615e-39, rel_tol=1e-6)
