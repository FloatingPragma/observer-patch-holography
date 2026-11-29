import json

import numpy as np

from . import __main__ as bench


def test_compared_menus_share_a_mean_and_differ_on_individual_tags():
    data = json.loads((bench.HERE / "results.json").read_text())
    registered, paper, balanced = [
        data["menus"][key] for key in ("registered", "paper", "balanced")
    ]
    for scenario in (registered, paper, balanced):
        values = scenario["weak_ratios"]
        assert np.isclose(np.mean([values["g" + str(i)] for i in range(1, 9)]), 2.25)
        assert values["trace"] == 0
    assert registered["weak_ratios"]["g2"] == 1 and registered["weak_ratios"]["g1"] == 3
    assert paper["weak_ratios"]["g2"] == 1.8 and paper["weak_ratios"]["g1"] == 2.52
    assert np.isclose(balanced["quadrupole_multiplier"], np.sqrt(2.5))
    assert all(v == 2.25 for k, v in balanced["weak_ratios"].items() if k != "trace")


def test_complex_colour_reference_and_finite_exposures():
    axis, templates, _ = bench.stocks()
    terms = bench.programs()["balanced"][1]
    assert abs(axis @ axis.conj() - 1) < 1e-12
    for tag, x in templates.items():
        assert np.isclose(np.vdot(x, x), 1)
        if tag != "trace":
            assert abs(np.trace(x)) < 1e-12
    data = json.loads((bench.HERE / "results.json").read_text())
    for lab in data["labs"]:
        for key in ("0.125", "0.0625"):
            for result in lab[key]["menus"].values():
                assert result["dark"]["trace"] == 0
                for tag, value in result["finite_ratios"].items():
                    lo, hi = result["ratios"][tag][1:]
                    assert lo <= value <= hi, (key, tag, value, lo, hi)
            balanced = lab[key]["menus"]["balanced"]["ratios"]
            coherent = balanced["mixed"]
            assert (coherent[1] <= 2.25 <= coherent[2]) or key == "0.125"
    weak = bench.respond(terms, 1e-4, axis, templates)
    assert (
        max(
            abs(weak[t] / weak["fundamental"] - 2.25) for t in templates if t != "trace"
        )
        < 1e-5
    )
