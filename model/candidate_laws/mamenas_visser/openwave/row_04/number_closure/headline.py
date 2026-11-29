"""Independent bounded check of the number tables, resource forecast and archived observer counts."""

from fractions import Fraction
import json
from math import expm1, isclose, log, sin, sqrt
from pathlib import Path


def check(data):
    assert data["group_order"] == 60 and data["settings"] == 120
    assert data["dimensions"] == [9, 18, 9]
    # Independently use A5 class characters. The two 5-cycle classes interchange the triplets.
    sizes = [1, 15, 20, 12, 12]
    t, tbar = (1 + sqrt(5)) / 2, (1 - sqrt(5)) / 2
    v, vprime = [3, -1, 0, t, tbar], [3, -1, 0, tbar, t]
    mixed = [a * b for a, b in zip(v, vprime, strict=True)]
    scalar, quad = [1] * 5, [5, 1, -1, 0, 0]
    irreps = (scalar, quad, vprime)
    mult = [
        sum(n * a * b for n, a, b in zip(sizes, mixed, rep, strict=True)) / 60
        for rep in irreps
    ]
    assert all(
        isclose(x, y, abs_tol=1e-14) for x, y in zip(mult, [0, 1, 0], strict=True)
    )
    assert data["intertwiner_multiplicities_mixed_to_11_by_target"] == {
        "scalar": 0,
        "quadrupole": 1,
        "alternating": 0,
    }
    tables = data["transition_tables_input_then_output"]
    for case in (
        "native_both_settings",
        "quarter_exchange_both_settings",
        "equivariant_conversion_idle",
    ):
        assert tables[case] == [[int(i == j) for j in range(3)] for i in range(3)]
    alt = [
        [Fraction(1), 0, 0],
        [0, 1 - Fraction(5, 18), Fraction(5, 18)],
        [0, Fraction(5, 9), 1 - Fraction(5, 9)],
    ]
    for observed, expected in zip(
        tables["equivariant_conversion_active"], alt, strict=True
    ):
        assert all(abs(a - b) < 1e-15 for a, b in zip(observed, expected, strict=True))
    # The unordered-edge stabilizer is a half-turn. Resolve exchange and that turn.
    source = [(9 + sign * 1) // 2 for sign in (1, -1)] * 2
    target = [(6 + sign * 2) // 2 for sign in (1, -1)]
    target += [(3 + sign * -1) // 2 for sign in (1, -1)]
    assert data["edge_stabilizer_multiplicities_source_target"] == [
        list(t) for t in zip(source, target, strict=True)
    ]
    assert sum(min(a, b) for a, b in zip(source, target, strict=True)) == 9
    assert tables["seam_covariant_conversion_active"] == [
        [1, 0, 0],
        [0, 0.5, 0.5],
        [0, 1, 0],
    ]
    assert (
        tables["seam_covariant_conversion_idle"]
        == tables["equivariant_conversion_idle"]
    )
    m = data["bookings"]
    assert m == 150
    ctrl = data["coherent_small_rotation_control"]
    eps = sin(ctrl["angle"]) ** 2
    assert isclose(ctrl["single_loss"], eps) and isclose(
        ctrl["unmonitored_final_loss"], sin(m * ctrl["angle"]) ** 2
    )
    assert m * eps < ctrl["unmonitored_final_loss"] <= m * m * eps
    for n, values in data[
        "forecast_if_zero_errors_two_meters_familywise_99_percent"
    ].items():
        p = -expm1(log(0.01 / 480) / int(n))
        assert isclose(p, values["zero_error_upper_each"])
        assert isclose(min(1, m * m * 18 * p), values["unmonitored_150_loss_upper"])
    old = data["prior_optical_start_counts"]
    assert [k["seed"] for k in old] == [440871, 440872]
    assert [k["original_singles"] for k in old] == [357, 392]
    for k, single, refused in zip(old, [351, 384], [6, 8], strict=True):
        assert k["arms"]["native"] == {
            "agreed_single": single,
            "at_launch": single,
            "incomplete": refused,
        }
        for ctrl in ("equalized_reader", "sector_loss"):
            assert k["arms"][ctrl]["agreed_single"] == 0
    assert (
        sum(
            k["arms"]["quarter_exchange"]["agreed_single"]
            - k["arms"]["quarter_exchange"]["at_launch"]
            for k in old
        )
        == 676
    )


if __name__ == "__main__":
    check(json.loads(Path(__file__).with_name("records.json").read_text()))
    print(
        "Reconstructed number-sector transfer and A5 conversion. 735 two-reader singles in 749 archived starts."
    )
