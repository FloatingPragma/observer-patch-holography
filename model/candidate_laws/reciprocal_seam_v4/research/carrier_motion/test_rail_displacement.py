"""Recheck displacement rank using exact leading minors and corrupted sensors."""

import json

import numpy as np
import pytest
import sympy as sy

from . import rail_displacement as d
from .rail_motion import read


def test_exact_lower_bounds_and_panel_agreement():
    got = d.make()
    stored = read("rail_displacement")
    assert got["source"] == stored["source"] and got["inputs"] == stored["inputs"]
    assert got["largest_difference"] < 0.000562
    t = json.loads((d.PATCH / "trits.json").read_bytes())
    r = json.loads((d.PATCH / "receipt.json").read_bytes())
    u = json.loads(d.GUIDE.read_bytes())
    a = sy.Matrix(d.SIGN.T.tolist()) / 8
    b = sy.Matrix((d.START * 16).astype(int).tolist()) / 16
    p = sy.Matrix(d.prefix(u["edges"]).tolist())
    for key in ("P", "Q"):
        raw = got["panels"][key]["raw"]
        trits = sy.Matrix(
            [
                [sy.Rational(v - w, v + w + u) for _, v, w, u in row]
                for row in t["outward"][key]
            ]
        )
        lookup = r["exterior"][key]
        order = [lookup["sorted_bins"].index(v[2]) for v in u["panels"][key]["held"]]
        y = sy.Matrix(lookup["counts"])[:, order] / r["copies"]
        for label, start, bound in (
            ("positions", sy.zeros(8, 11), 918),
            ("displacements", b, 184),
        ):
            response = a * (y - start) * p * trits / 2
            x = raw[label]
            compare = stored["panels"][key]["raw"][label]
            assert x["third_lower"] == pytest.approx(
                compare["third_lower"], abs=2e-11, rel=0
            )
            floor = sy.Rational(bound, 100000) + sy.Rational(
                str(x["trit_bound"] + x["sampling_bound"] + 1e-9)
            )
            g = response * response.T - floor**2 * sy.eye(3)
            assert all(g[:j, :j].det() > 0 for j in (1, 2, 3))
        material = got["panels"][key]["signed_material"]
        assert material["minimum_resolved_shift"] > 0.648
        np.testing.assert_allclose(
            material["mean_displacement_per_count"],
            stored["panels"][key]["signed_material"]["mean_displacement_per_count"],
            atol=1e-12,
            rtol=0,
        )


def test_collapsed_polarizations_and_missing_placement():
    r = json.loads((d.PATCH / "receipt.json").read_bytes())
    u = json.loads(d.GUIDE.read_bytes())
    trits = json.loads((d.PATCH / "trits.json").read_bytes())
    panel, counts = u["panels"]["P"], r["exterior"]["P"]
    w = d.frequencies(panel, counts, r["copies"])
    z = np.array(trits["outward"]["P"])
    plane = z[:, np.arange(12) % 2]
    report = d.raw_certificate(w, r["copies"], plane, d.prefix(u["edges"]))
    assert all(t["third_lower"] < 0 for t in report.values())
    still = d.raw_certificate(d.START, r["copies"], z, d.prefix(u["edges"]))
    assert still["displacements"]["third_lower"] < 0 < still["positions"]["third_lower"]
    counts["sorted_bins"][2] = counts["sorted_bins"][1]
    with pytest.raises(ValueError, match="duplicate"):
        d.frequencies(panel, counts, r["copies"])
