"""Necessary response of one common scalar matching coordinate."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
E, H = F(".00001001"), F(".00007101")


def inputs():
    paths = [
        OUT.with_name(stem + ".json") for stem in ("nested_stress", "local_variations")
    ]
    n, local = (json.loads(path.read_bytes()) for path in paths)
    assert n["unit"] == local["unit"] == 10**10
    assert (
        n["columns"][3:5] == local["derived"][1:] == ["middle_modular", "whole_modular"]
    )
    diff = n["differences"]
    assert diff["plus"][3] == diff["minus"][3] == 0
    assert [row["measured_links"] for row in local["trials"]] == [[3], [3, 2]]
    bank = [
        diff["weak"][3:5],
        diff["second"][3:5],
        *(row["calibrated"][1:] for row in local["trials"]),
        [0, diff["plus"][4] - diff["minus"][4]],
    ]
    return {p.name: sha256(p.read_bytes()).hexdigest() for p in paths}, {
        key: (F(m, n["unit"]), F(w, n["unit"]))
        for key, (m, w) in zip("UHABY", bank, strict=True)
    }


def corners(pair, hidden=False):
    m, w = pair
    return product([m] if hidden else [m - E, m + E], [w - H, w + H])


def prediction(pair, base, hidden):
    def calibration(mw, ref, mark):
        c = mw[0] / ref[0]
        return c, (mw[1] - c * ref[1]) / mark[1]

    rows = [
        calibration(*items)
        for items in product(corners(pair), corners(base), corners(hidden, True))
    ]
    return dict(
        nominal=list(map(str, calibration(pair, base, hidden))),
        outer=[[str(min(v)), str(max(v))] for v in zip(*rows, strict=True)],
    )


def positive(rows, first, second, scale):
    m, w = rows[first]
    p, q = rows[second]
    lower_w = w - scale * q - (1 + scale) * H
    lower_minus_m = scale * p - m - (1 + scale) * E
    assert lower_w > 0 and lower_minus_m > 0
    return lower_w, lower_minus_m


def read():
    pins, b = inputs()
    y = b["Y"][1]
    assert y > H and b["B"][0] > E
    fixed = positive(b, "A", "B", F(5, 8))
    x = positive(b, "H", "U", F(3, 20))
    z = positive(b, "A", "B", F(129, 200))

    # Ratio of affine functions on k>=1 lies between k=1 and k→∞.
    # For the infinite endpoint use the slopes, not the intercepts.
    def endpoints(v, t):
        return (sum(v), v[1]), (sum(v) + 2 * (1 + t) * (H + E), v[1] + 2 * (1 + t) * E)

    lx, ux = endpoints(x, F(3, 20))
    lz, uz = endpoints(z, F(129, 200))
    low = min(a / b for a, b in zip(lz, ux, strict=True))
    high = max(a / b for a, b in zip(uz, lx, strict=True))
    assert F("6.7") < low < high < F("9.5")
    return dict(
        inputs=pins,
        errors=[str(E), str(H)],
        held={key: prediction(b[key], b["B"], b["Y"]) for key in "UHA"},
        fixed_over_Y_above=str(sum(fixed) / (y + H)),
        X_over_Y_above=str(sum(x) / (y + H)),
        Z_over_X_bounds=[str(low), str(high)],
        observed_volume_derivatives=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
