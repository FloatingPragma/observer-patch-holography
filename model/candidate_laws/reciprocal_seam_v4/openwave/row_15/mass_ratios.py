"""Conditional neutral balance and a held terminal charge forecast, in four-count units."""

from hashlib import sha256
import json
from math import acos, pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).parent
OUT = HERE / "mass_ratios.json"
SOURCES = (
    "nine_meter.json",
    "../row_14/mobile_charge.json",
    "../row_02/three_cells.json",
)
NP = (1.00137841946, 0.00000000040)
PE = (1836.152673426, 0.000000032)
PRICE_ERROR = 0.0001
PORT_ERROR = 1e-6


def target():
    # Corners of the individual +/- quoted uncertainties, rounded outwards.
    return [(NP[0] - 1 + s * NP[1]) * (PE[0] + s * PE[1]) + s * 1e-10 for s in (-1, 1)]


def price(rows, unit, column=None):
    def total(data):
        return sum(data) if column is None else sum(x[column] for x in data)

    return (
        sum(total(r["square"]) / 108 + pi * total(r["odd"]) / 2 for r in rows[:4])
        / unit
    )


def lower(record, error):
    """Use only the raw three-ray projections at zero cell momentum."""
    central = record["checks"][0]
    assert central["k"] == 0
    p = (3 * sum(ray[1] for ray in central["terminal"]) - 1) / 2
    return [
        2 * acos(sqrt(min(1.0, max(0.0, p - s * (4.5 * error + 1e-12)))))
        for s in (-1, 1)
    ]


def report():
    files = {name: (HERE / name).read_bytes() for name in SOURCES}
    held, mobile, cells = map(json.loads, files.values())
    for key in ("unit", "holders", "manifest", "path_sha256", "layers"):
        assert held[key] == mobile[key]
    unit = held["unit"]
    assert mobile["external_P"] == round(unit / 3)
    n, p = (price(held[t]["stops"], unit) for t in ("N", "P"))
    mn, mp = (
        [price(mobile[t], unit, i) + extra for i in range(2)]
        for t, extra in (("N", 0), ("P", 1 / 3))
    )
    lo, hi = (n - p + s * 2 * PRICE_ERROR for s in (-1, 1))
    a, b = target()
    assert held["sweeps"][:2] == [0, 1]
    zero, one = held["ports"]["terminal_L"][:2]
    z0 = (zero[0] - zero[1]) / (2 * unit)
    assert zero[2] == zero[3] and z0 > PORT_ERROR
    panels = []
    for row in cells["charged"]:
        e_lo, e_hi = lower(row, cells["raw_error"])
        low, high = (a - 1) * e_lo, b * e_hi
        assert 0 < low < high < pi / 2
        # Zero-stop real and imaginary calibration errors enter separately.
        panels.append(
            {
                "field": row["field"],
                "four_count_lower": [e_lo, e_hi],
                "held_gap_over_lower": [lo / e_hi, hi / e_lo],
                "predicted_gap": [low, high],
                "required_extra_N_minus_P": [lo - high, hi - low],
                "required_clock_multiplier": [lo / high, hi / low],
                "predicted_d_minus_c_min": 2
                * ((z0 - PORT_ERROR) * sin(low) - PORT_ERROR),
            }
        )
    return {
        "sha256": {name: sha256(data).hexdigest() for name, data in files.items()},
        "codata_2022_np_pe": [NP, PE],
        "np_difference_in_electrons": [a, b],
        "price_error": PRICE_ERROR,
        "held_N_P": [n, p],
        "mobile_N_P": [mn, mp],
        "held_gap": [lo, hi],
        "mobile_gap": [
            min(mn) - max(mp) - 2 * PRICE_ERROR,
            max(mn) - min(mp) + 2 * PRICE_ERROR,
        ],
        "required_four_count_lower": [lo / b, hi / (a - 1)],
        "raw_error": cells["raw_error"],
        "neutral_four_count": lower(cells["neutral"], cells["raw_error"]),
        "port_error": PORT_ERROR,
        "port_d_minus_c": (one[3] - one[2]) / unit,
        "trials": panels,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
