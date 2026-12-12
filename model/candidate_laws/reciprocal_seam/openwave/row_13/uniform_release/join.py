"""Check that a single release per charge passes all three conditional tests."""

import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from ..released_field.complete_sphere import require

HERE = Path(__file__).resolve().parent


def check():
    def read(name):
        return json.loads((HERE.parent / name / "readings.json").read_bytes())

    x = read("uniform_release")
    sensor = read("uniform_source")
    nz = read("neutral_floor")
    charged = read("charged_floor")
    for meta in (sensor, nz, charged):
        for label in ("level1_manifest_sha256", "release"):
            require(x[label] == meta[label], "Archive or release")
    for label in ("sphere_sha256", "wasm_sha256", "reader_sha256"):
        require(x[label] == sensor[label], "Chart or binary")
    require(
        sensor["design_sha256"]
        == sha256((HERE.parent / "uniform_source/DESIGN.md").read_bytes()).hexdigest(),
        "Sensor protocol",
    )
    R = F(nz["max_resistance"])
    require(R < 6, "Rounding budget")
    for i, name in enumerate(("neutral", "positive")):
        floor = (nz["equal"], charged)[i]
        aperture = sensor[name]
        a = x["outcomes"][3 * i]
        b = x["outcomes"][2 - i]
        require(
            a["charge"] == b["charge"] == i and a["layout"] == aperture["sites"], "Arm"
        )
        require(F(a["minimum_gradient"]) == F(floor["source_work"]), "Source gradient")
        require(
            F(a["uniform_residual_upper"]) < F(1, 20)
            and F(aperture["combined_lower"]) > 7,
            "All-time score",
        )
        require(F(a["change_if_resolved"]) < 0, "Resolved alternative")
        low = F(floor["minimum_work"])
        gap = low - F(a["released_work"])
        require(
            F(a["unshaped"]) > low and F(b["released_work"]) > low,
            "Omission and cross controls",
        )
        require(gap > F((16, 7)[i], 1000), "Static gaps")
        # Even allowing an absolute 0.0004 error on all 45 raw pair moments.
        guarded = gap - 45 * R * F(4, 10000) / 18
        require(guarded > F(1, 1000), "Robust lower gap")
        print(name, "gap", float(gap), "guarded", float(guarded))


if __name__ == "__main__":
    check()
