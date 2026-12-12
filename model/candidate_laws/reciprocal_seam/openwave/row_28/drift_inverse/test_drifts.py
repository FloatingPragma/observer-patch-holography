from fractions import Fraction as F
from itertools import product
from pathlib import Path
import runpy

api = runpy.run_path(str(Path(__file__).with_name("inverse.py")))


def test_sixth_rejects_changing_term():
    controls = api["report"]()["controls"]
    e = "0.00005"
    a, b, c = [controls[k]["simultaneous"][e] for k in ("screen", "other_rate", "changing")]
    assert a["vacuum_rate_if_real"][1] < b["vacuum_rate_if_real"][0]
    assert c["sixth_excludes_family"]
    assert c["dust_lower"] > 1270 and c["radiation_lower"] > 4.47 and c["home_squared_lower"] > 3742
    assert all(x > 0 for x in controls["changing"]["coefficients"][1:4])
    assert not controls["screen"]["simultaneous"]["0.01"]["bounded"]


def test_all_error_corners():
    for case in api["report"]()["controls"].values():
        lines = list(map(F, case["cm_s_per_decade"]))
        e = F("0.00005")
        r = api["bound"](lines, e)
        center = api["solve"](lines)[-1]
        lo, hi = map(F, r["vacuum_rate_if_real"])
        for corner in product([-e, e], repeat=6):
            perturbed = [x+y for x, y in zip(lines, corner, strict=True)]
            _, coef, _, _, residual = api["solve"](perturbed)
            assert lo*lo <= coef[3] <= hi*hi
            assert abs(residual-center) <= r["sixth_residual_radius"]
