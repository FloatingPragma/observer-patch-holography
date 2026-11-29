"""Attach the independently commissioned current probe to the short native source."""

import json
from math import isclose, sqrt
from pathlib import Path

from model.executable_model import federation

from . import measure


HERE = Path(__file__).resolve().parent
SHORT = HERE.parents[2] / "row_20_electric/guard_echo/short/results.json"


def run():
    native = json.loads(SHORT.read_bytes())
    board = federation(2)
    for dwell in measure.DWELLS:
        c = measure.contact_calibration(dwell, 8)
        standards = {str(q): measure.exits(q, dwell, c) for q in measure.SIGNS}
        for n, panel in native["panels"]["1"]["finite_guide_records"].items():
            aperture = panel["joined_charge_clock_aperture"]
            fixed = set(panel["end_calibration_pin_ports"])
            source = measure.instrument_ports(
                board, aperture, panel["physical_guide_rails"] + list(fixed)
            )
            assert fixed.isdisjoint(source["source_dimer"] + [source["station"]])
            assert len(source["visits"]) == 4
            limits = []
            for name in ("parent", "cold", "source_cut", "injected"):
                original = panel["arms"][name]["parent_and_aperture_rows"]
                rates = [
                    {
                        "parent_exchange": arm["parent_read"],
                        "charge_then_clock_per_original_launch": arm[
                            "charge_and_clock_law_per_original"
                        ],
                    }
                    for arm in original
                ]
                extended = measure.joined_arm(rates, standards)
                for parent, joined in zip(original, extended, strict=True):
                    # The zero-charge return Kraus operator is scalar with unit magnitude.
                    # This equality also applies to any subsequent complete mode/vacuum read.
                    neutral = parent["charge_and_clock_law_per_original"][1]
                    x = joined["banks"]["X"][1]
                    assert all(
                        isclose(a, b[0], abs_tol=1e-15) and b[1] == 0
                        for a, b in zip(neutral, x, strict=True)
                    )
                low, high = original[0]["before_opening_light_probability_interval"]
                limits.append((low, high))
                if name == "parent":
                    for i in (0, 2):
                        total = sum(original[0]["charge_and_clock_law_per_original"][i])
                        eps = original[0][
                            "max_tag_amplitude_difference_from_native_opening"
                        ]
                        assert sqrt(total) > eps
            excess = limits[0][0] - max(limits[1][1], limits[2][1])
            assert excess > 0 and isclose(
                excess,
                panel["pre_opening_light_excess_lower_with_and_without_parent_read"][0],
                abs_tol=1e-15,
            )
            print(
                f"{n} dimers, {dwell}π: terminal probe {source['source_dimer']}, "
                f"balanced light excess ≥ {excess:.8g} on the short calendar."
            )


if __name__ == "__main__":
    run()
