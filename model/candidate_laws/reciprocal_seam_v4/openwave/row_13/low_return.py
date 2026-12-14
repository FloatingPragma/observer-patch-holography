"""Three relative phases at low price, or one approximate high probe."""

import json
from hashlib import sha256
from math import cos, sqrt
from pathlib import Path

from . import price_disturbance as prior

HERE = Path(__file__).parent
ODD = 0.001
DELAYS = (0, 1, 135, 136)
RAW = (
    "steady_floor",
    "../row_14/mobile_charge",
    "price_disturbance",
    "last_price",
    "singlet_cuts",
    "whole_move",
)


def retained(t, loss):
    """Lower probability of any effect with floor t inside the low pair."""
    return max(0.0, sqrt(t * (1 - loss)) - sqrt((1 - t) * loss)) ** 2


def crossing_floor(motion, name):
    # Same launches for both starts, which are disjoint recorded outcomes.
    assert [r["start"] for r in motion[name]] == [4, 5]
    rows = [r["fixed_ends"] for r in motion[name]]
    a, b, x, y = map(sum, zip(*rows, strict=True))
    threshold = 14_500_000 if name == "N" else 9_200_000
    shift = threshold + 2 * 20_000
    assert a > shift
    assert 4 * (a - shift) * (b - shift) > (2 * x - a - b) ** 2 + (2 * y - a - b) ** 2
    return threshold / motion["unit"]


def run():
    files = [(HERE / (key + ".json")).read_bytes() for key in RAW]
    n, p, old, last, cuts, motion = map(json.loads, files)
    out = dict(
        sha256=dict(zip(RAW, map(lambda b: sha256(b).hexdigest(), files), strict=True)),
        manifest=n["manifest"],
    )
    assert n["manifest"] == p["manifest"] == old["manifest"] == cuts["manifest"]
    assert n["holders"] == p["holders"] == cuts["holders"]
    assert old["sha256"]["last_price"] == out["sha256"]["last_price"]
    assert n["unit"] == p["unit"] == cuts["unit"] == 10**9
    for field in ("manifest", "holders", "unit", "layers"):
        assert n[field] == p[field] == motion[field]
    assert motion["companion"] == p["companion"]
    for key in ("singlet_cuts", "../row_14/mobile_charge"):
        assert motion["sources"][Path(key).name + ".json"] == out["sha256"][key]
    for name, angles, eps, extent, spacing in (
        ("N", n["phases"], 0.0011, 10.30, 0.064),
        ("P", p["angles"], 0.000006, 9.67, 0.083),
    ):
        _, c, _, s, g, t = prior.LIMITS[name]
        phase = (angles[1] - angles[0]) / 1e9
        stop = []
        for cut in cuts[name]["stops"]:
            a, b, x, y = [v / 1e9 for v in cut["split"]]
            m = (a + b) / 2
            stop.append(m * (1 - m) - ((x - m) ** 2 + (y - m) ** 2) / 2)
        data = last["N_charge" if name == "N" else "P"]["rates"]
        z = min(
            ((rates[prior.SITE][1][0] - rates[prior.SITE][1][1]) / 1e12 - 2e-9)
            for rates in data
        )
        d = sqrt(z) * (1 if name == "N" else 3) - 0.000003 - eps / 2
        large = (sqrt(1e-7) + eps / 2) / d
        small = sqrt(1e-5) / c
        leak = 4 * ODD
        move = crossing_floor(motion, name)
        out[name] = dict(
            fixed_ends_either_direction=move,
            disturbed_either_direction=retained(move, leak),
            relative_phase=phase,
            sweeps=list(DELAYS),
            odd=[(1 - cos(k * phase)) / 4 for k in DELAYS],
            unread_split_odd=stop,
            low_loss_bound=leak,
            price_change_cap=extent * leak + spacing * sqrt(8 * ODD),
            gap_cap=(sqrt(g * (1 - leak)) + sqrt(leak * (1 - g))) ** 2,
            tag_floor=(sqrt(t * (1 - leak)) - sqrt(leak)) ** 2,
            min_odd_for_any_cut=(1 - s) / 4,
            min_odd_for_gap=(1 - g) / 4,
            centred_high_overlap=d,
            local_loss_bound=(large + small) ** 2,
        )
    # Same inventory, excluding the external link from both prices.
    assert n["duration"][1] + 400_000 < 3_069_000_000
    assert p["prices"][0] - 400_000 > 3_123_000_000
    assert max(last["caps"]["N"]) < 1330
    out["N"]["stationary_ceiling"] = (
        3.069 + (13.30 - 3.069) * out["N"]["low_loss_bound"]
    )
    out["P"]["stationary_floor"] = 3.123
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
