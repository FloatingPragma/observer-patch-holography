"""Finite local calibrations for transfer on the two mobile price lines."""

from pathlib import Path
from hashlib import sha256
from math import hypot, sqrt
import json

HERE = Path(__file__).parent
LOW = 1e-4
HIGH = 1e-7
SITE = 6
D = 0.0036
# neutral multiplicity, local overlap bound, excluded shift, two split caps, tag floor
LIMITS = {
    "N": (2, 0.071, 0.897, 0.362, 0.033, 0.370),
    "P": (3, 0.164, 1.108, 0.408, 0.028, 0.172),
}


def amplitude(counts):
    a, b, x, y = counts
    return hypot(2 * x - a - b, 2 * y - a - b) / 2e9


def run():
    raw = {
        k: (HERE / (k + ".json")).read_bytes()
        for k in ("rim_price", "last_price", "singlet_cuts")
    }
    out = {"sha256": {k: sha256(v).hexdigest() for k, v in raw.items()}}
    rim, last, cuts = map(json.loads, raw.values())
    assert last["source"] == out["sha256"]["rim_price"]
    assert rim["unit"] == cuts["unit"] == 10**9 and last["unit"] == 10**12
    out.update(
        holder=cuts["holders"][SITE],
        manifest=cuts["manifest"],
        low_limit=LOW,
        high_limit=HIGH,
    )
    for name, (n, c, a, s, g, t) in LIMITS.items():
        high = last["N_charge" if name == "N" else "P"]
        rows = []
        for low, edge, cut in zip(
            rim[name], high["rates"], cuts[name]["stops"], strict=True
        ):
            u = n * amplitude(low[SITE]) - n * 0.00006
            plus, minus = edge[SITE][1]
            d = sqrt(((plus - minus) * 1e-12 - 2e-9) * (1 if name == "N" else 9)) - (
                0.001103 if name == "N" else 0.000009
            )
            assert u > c and d > D
            flip = 2 * max(0, amplitude(cut["split"]) - 0.00006) ** 2
            rows.append(
                {
                    "low_overlap_min": u,
                    "high_overlap_min": d,
                    "mark_down_min": flip,
                    "required_first_disagreement": flip * c * c,
                }
            )
        short = LOW / c**2
        leak = short + (sqrt(HIGH) / D + sqrt(short)) ** 2
        assert leak < min(t, 1 - s)
        out[name] = dict(
            offsets=rows,
            split_price=a * (1 - s - short),
            gap_price=a * (1 - g - short),
            loss_cap=leak,
            tag_floor=(sqrt(t * (1 - leak)) - sqrt(leak)) ** 2,
            gap_cap=(sqrt(g * (1 - leak)) + sqrt(leak * (1 - g))) ** 2,
        )
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
