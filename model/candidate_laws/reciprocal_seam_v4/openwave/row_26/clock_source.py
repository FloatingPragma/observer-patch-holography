"""What a matched volume and interval would require of two local directions."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from . import lapse_volume as source
from ..rest_reference.eligible import require

OUT = Path(__file__).with_suffix(".json")


def ceiling(n, z):
    # ln 2 = 2 atanh(1/3). Enclose the tail by a geometric series.
    require(n > 1 and z >= 1, "clock or pressure scale")
    log2 = 2 * sum(F(1, (2 * k + 1) * 3 ** (2 * k + 1)) for k in range(7))
    require(log2 + 2 * F(1, 15 * 3**15) * F(9, 8) < F(".69315"), "log bound")
    return 1 + F(3, n - 1) * (F("1.3863") + z**n - 1)


def compare(n, z, volume):
    limit = ceiling(n, z)
    require(limit < volume, "no exclusion")
    margin = F(n - 1, n) * (1 - (limit / volume) ** 2)
    return dict(
        n=n,
        volume_lower=float(volume),
        volume_upper_if_envelope=float(limit),
        required_sup_negative_radial_gt=float(margin),
        required_sup_negative_boost_difference_gt=float(3 * margin),
    )


def run():
    raw = source.OUT.read_bytes()
    upstream = json.loads(raw)
    z = F(upstream["receive_interval"] + 1, upstream["send_interval"])
    rows = {}
    for name, n, volume in (
        ("if_long_contrast_gives_area", 25, F("1.22895")),
        ("if_only_ceiling_with_declared_reference_scale", 50, F("1.11968")),
    ):
        require(upstream[name]["volume_ratio_lower"] > volume, "volume margin")
        rows[name] = compare(n, z, volume)
    return dict(
        source=upstream["source"],
        lapse_volume_sha256=sha256(raw).hexdigest(),
        assumed_clock_limit=str(z),
        comparisons=rows,
        measured_radial_contraction=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
