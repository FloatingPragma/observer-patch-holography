"""Two supported apertures and an exact three-to-four detector control."""

from fractions import Fraction as Q
import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_28.operational_endpoint.gain.patches import (
    read,
)


def test_record():
    result = read.run()
    assert json.loads(json.dumps(result, default=str)) == json.loads(
        read.OUT.read_text()
    )
    assert [row["gain_squared"] for row in result["experiments"]] == [
        Q(9, 16),
        Q(949, 960),
    ]
    assert (
        Q(12, 10**9)
        < result["closest"]["gap_bounds"][0]
        < result["closest"]["gap_bounds"][1]
        < Q(14, 10**9)
    )
    assert (
        Q(7, 10**6)
        < result["closest_rational"]["gap_bounds"][0]
        < result["closest_rational"]["gap_bounds"][1]
        < Q(8, 10**6)
    )


def test_exact_coincidence_control():
    # Supplied principal phases 3δ, 4δ. Both are below pi/3.
    p = read.P
    c = 63 * pow(64, -1, p) % p
    c3 = (4 * c**3 - 3 * c) % p
    c4 = (8 * c**4 - 8 * c**2 + 1) % p
    assert read.alias_degrees(np.diag([1, c3, c4]))[5] >= 1
