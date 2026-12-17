"""Independent test of scalar area families on the two enclosing interventions."""

import json
from math import asin, cos, log, log2, pi, sin, sqrt

from . import enclosing as source


def same_volume(r, q):
    """Area / (4 pi L^2), holding the reference volume of this one rim."""

    def volume(chi):
        return chi - sin(chi) * cos(chi)

    target = (0.5 / q) ** 1.5 * volume(asin(r))
    assert 0 < target < pi / 2
    lo, hi = 0.0, pi / 2
    for _ in range(64):
        mid = (lo + hi) / 2
        if volume(mid) < target:
            lo = mid
        else:
            hi = mid
    return q * sin(hi) ** 2


def read(row):
    # Rate errors are stratified by intervention, conditional on frozen tickets.
    slopes = []
    for name in ("transfer", "load"):
        low, high = row[name]["clock"]["banks"]

        def bits(bank):
            frequencies = [x / (2 * source.N) for x in bank["public"]]
            assert abs(sum(frequencies) - 1) < 1e-12
            return -sum(x * log2(x) for x in frequencies)

        slopes.append((bits(high) - bits(low)) / (2 * source.H))
    tickets = []
    for record in row["calibration"]["routes"]:
        lo, mid, hi = record["band"]
        tickets.append(max(mid - lo, hi - mid))
    err = (
        sum(tickets) / 2
        + 1 / source.DEN
        + 3 * 0.67 * source.PUBLIC / (log(2) * source.H)
    )
    return slopes[0], slopes[1], err


def test_single_scalar():
    data = json.loads(source.OUT.read_bytes())
    assert (
        data["manifest"]
        == "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
    )
    assert data["errors"]["failure"] < 2.1e-8
    assert [s["R"] for s in data["stations"]] == list(source.RIMS)
    (a, b, e), _, (c, d, f) = map(read, data["stations"])
    assert c > f and a - e > c + f and b > e and d > f
    det = (a - e) * (d - f) - (b + e) * (c + f)
    assert det > 0.0782 and det / (a + b + c + d) > 0.0682
    assert (a - e - c - f) / 2 > 0.0407
    for row, target in zip(
        data["stations"], (0.09864932, 0.23772258, 0.39257137), strict=True
    ):
        r = row["R"]
        shift = (same_volume(r, 0.5 + source.H) - same_volume(r, 0.5 - source.H)) / (
            2 * source.H
        )
        assert abs(shift - target) < 1e-8
        t, l, err = read(row)
        assert l - err > shift
        n = sqrt(1 - r * r)
        assert abs(t - n * (sqrt(2) - 1) / (2 * r)) < err
        assert abs(l - (1 - n * (sqrt(2) + 1) / 2) / r) < err


if __name__ == "__main__":
    test_single_scalar()
