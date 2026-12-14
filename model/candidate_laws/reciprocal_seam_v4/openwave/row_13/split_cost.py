"""Infer stationary price from one end sign and compare a matched split report."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import hypot, sqrt
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**9
ERR = F(80, 10**6)  # per compressed end effect
# g, h, shift, witness slope, blank cap, marked floor, marked floor on line one
SETTINGS = {
    "N": (610, 3880, 220, 1800, 990, 2000, 2000),
    "P": (800, 940, 80, 468, 1020, 2360, 2700),
}


def matrix(row):
    a, b, x, y = (F(z, UNIT) for z in row)
    m = (a + b) / 2
    return a, b, (x - m) ** 2 + (y - m) ** 2


def below(row, upper, sign=1):
    a, b, c = matrix(row)
    left = upper - ERR - sign * a
    assert left > 0 and left * (upper - ERR - sign * b) > c


def certify(row, g, h, shift, slope):
    # Bound the norm on the entire odd subspace through just two columns.
    a, b, c = matrix(row)
    inv = 1 / (shift + h)
    bound = 1 / slope - inv
    d1 = bound / (1 / shift - inv) - a - ERR
    d2 = bound / (1 / (shift + g) - inv) - b - ERR
    assert d1 > 0 and d1 * d2 > c


def control(row, even):
    a, b, c = matrix(row)
    gap = hypot(float(a - b), 2 * sqrt(float(c)))
    small = (float(a + b) - gap) / 2
    quiet = small - gap if even else small
    assert 0 < quiet < 1 - 2 * gap
    # Price on line one changes by this fraction of the level spacing.
    mix = (gap + (float(b - a) if even else float(a - b))) / 2
    return [round(v * UNIT) for v in (2 * gap, quiet, mix)]


def run():
    raw = {
        name: OUT.with_name(name + ".json").read_bytes()
        for name in (
            "singlet_cuts",
            "split_mark",
            "steady_floor",
            "rim_price",
            "slot_floor",
        )
    }
    digests = {name: sha256(data).hexdigest() for name, data in raw.items()}
    cuts, mark, neutral, rim, slots = map(json.loads, raw.values())
    assert mark["cuts_sha256"] == digests["singlet_cuts"]
    for key in ("steady_floor", "slot_floor"):
        assert rim["source"][key + "_sha256"] == digests[key]
    assert cuts["mobile_sha256"] == rim["source"]["mobile_charge_sha256"]
    for data in (neutral, mark, rim["source"], slots):
        assert all(
            cuts[k] == data[k] for k in ("manifest", "holders", "layers", "path_sha256")
        )
    assert all(data["unit"] == UNIT for data in (cuts, mark, neutral, rim))
    assert cuts["holders"][-2:] == [1557806850, 1557806862]
    result = dict(sha256=digests, manifest=cuts["manifest"], unit=UNIT)
    (layer,) = (k for k, edges in enumerate(cuts["layers"]) if 8 in edges)
    port = 1 + cuts["layers"][layer].index(8)
    for name, params in SETTINGS.items():
        assert len(cuts[name]["stops"]) == len(mark[name]) == 4
        g, h, shift, slope, blank, marked, first = (F(k, 10000) for k in params)
        # Low-price intervals and the separated complementary tail follow rim_price.
        low = neutral["duration"] if name == "N" else rim["P_uniform"]
        assert low[1] - low[0] - 800000 > g * UNIT
        assert low[2] - low[0] - 800000 > h * UNIT
        for band in slots[name]:
            margin = (
                F(
                    80_000_000 * (band["residual_max_pico"] + 110),
                    band["chord_min_nano"],
                )
                + 1010
            )
            assert band["price_min_micro"] * 1000 - margin - low[0] - 400000 > h * UNIT
        rows = []
        odd = []
        for offset, entry in enumerate(cuts[name]["stops"]):
            line = mark[name][offset][(layer - offset) % 4][port]
            odd.append(line[4])
            below(line[:4], blank)
            below(line[4:], -marked, -1)
            assert F(line[4], UNIT) - ERR > first
            certify(line[:4], g, h, shift, slope)
            rows.append(control(entry["split"], name == "N"))
        # Enclose the square root downwards after subtracting the cross term.
        a, b = marked * (1 - blank), blank * (1 - marked)
        loss = int(UNIT * (sqrt(a) - sqrt(b)) ** 2)
        assert a + b - F(loss, UNIT) > 0 and (a + b - F(loss, UNIT)) ** 2 >= 4 * a * b
        assert (a + b - F(loss + 1, UNIT)) ** 2 < 4 * a * b
        result[name] = dict(
            report_even=name == "N",
            control=rows,
            odd_first=odd,
            loss_lower=loss,
            price_gain_lower=int(UNIT * (slope * first - shift)),
        )
    return result


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
