"""Area sampling and an unweighted click on the complete Level 2 chart."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam.openwave.row_29.forced_step import (
    forced_step as charts,
)

HERE = Path(__file__).resolve().parent


def run():
    manifest = HERE.parents[3] / "runs/manifest.json"
    digest = sha256(manifest.read_bytes()).hexdigest()
    assert digest == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
    native = json.loads(
        (HERE.parents[1] / "operational_endpoint/record.json").read_text()
    )
    assert native["complete_manifest_sha256"] == digest
    sphere = charts.sphere_chart("observer 0", "registered", *charts.archive(2))
    area = sphere.areas
    total = sum(area)
    assert (
        sphere.closed and len(area) == 94 and total == 160 and area[1] == area[3] == 1
    )
    positive = set(range(39)) - {20, 36}
    assert sum(area[i] for i in positive) == total / 2

    # Coefficients multiply sqrt(A_i). Transversality is sum A_i c_i = 0.
    def reads(c):
        assert sum(a * x for a, x in zip(area, c, strict=True)) == 0
        weights = [a * x**2 for a, x in zip(area, c, strict=True)]
        return [x / sum(weights) for x in weights]

    flat = reads([1 if i in positive else -1 for i in range(len(area))])
    assert flat == [a / total for a in area]
    click = flat[1] / 7
    assert click == F(1, 1120) and click * (1 - click) == F(1119, 1254400)
    unit = reads([F(i == 1) - area[1] / total for i in range(len(area))])
    assert sum(unit) == 1 and unit[1] == F(native["level2"][0]["response"])
    assert unit[3] == F(1, 25440) and (6 * total * unit[3]).denominator == 53
    return dict(
        release=native["release"],
        complete_manifest_sha256=digest,
        faces=len(area),
        weight=str(total),
        balanced_face_1=str(flat[1]),
        biased_click=str(click),
        projected_face_1=str(unit[1]),
        projected_face_3=str(unit[3]),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(run(), indent=2))
